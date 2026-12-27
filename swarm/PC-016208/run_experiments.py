"""Main analysis pipeline for PC-016208: NR accuracy requirements for loud LISA MBHBs.

Stages:
  A: Marsat (2026) Table 2 cross-check + numerical convergence (dt/M, pad, taper, f_min,
     null_guard, TDI-1.5 vs 2.0, AE vs AET, static vs orbiting)
  B: 18-sim multi-resolution SXS v3 survey (all Levs, M_det in [1e5..1e7] Msun, z=1),
     distinguishing raw mismatch, (t,phi)-aligned mismatch, exact 8D extrinsic+M best-fit
     residual (linear CV + nonlinear Gauss-Newton), and 11D PN-augmented intrinsic
     projection & parameter bias, plus empirical multi-Lev convergence & extrapolation
  C: Inclination & higher-harmonic ablation (iota in [0..pi/2], ell_max in [2..8])
  D: Waveform length scaling on 176-orb SXS:BBH:1110, 148-orb 1415, and 66-orb 2265
  E: Isotropic sky/orientation Monte Carlo (24 draws x 6 representative simulations)
  F: Summary aggregation (improvement factors over SXS v3 & SpEC 2610.24283, FD N_FD grid)

Run with:
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  python3 submission/run_experiments.py --stage all
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gc
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import lisa_tdi as lt
import pn_derivatives as pdv
import sxs_rpdmb as sr

DATA_DIR = Path(os.environ.get("SXS_DATA_DIR", ".tmp/PC-016208/sxs_data"))
OUT_DIR = HERE / "results"
MANIFEST_PATH = HERE / "sxs_manifest.json"

# Default reference viewing angles matching Marsat (2026, arXiv:2612.13688) Table 2 / Sec. VI.1
STD_ANGLES = {
    "iota": math.pi / 3.0,
    "phi0": 0.7,
    "lam": 1.0,
    "beta": math.pi / 6.0,
    "psi": 1.2,
}
Z_REF = 1.0
DL_REF = lt.luminosity_distance_mpc(Z_REF)  # 6797.436 Mpc (Planck 2018)
MASSES_DEFAULT = [1.0e5, 3.0e5, 1.0e6, 3.0e6, 1.0e7]
SNRS_TARGET = [100.0, 300.0, 1000.0, 3000.0, 10000.0]

# Exact 8D NR parameter names + 3D aligned intrinsic names
NAMES_8D = ["lnM", "lndL", "tc", "phi0", "iota", "psi", "lam", "beta"]
NAMES_11D = NAMES_8D + ["eta", "chi_s", "chi_a"]


# ---------------------------------------------------------------------------
# Loading & alignment utilities
# ---------------------------------------------------------------------------
def load_sim_lev(sid: str, lev: str, align_to_peak: bool = True) -> Dict:
    """Load one decoded SXS v3 simulation resolution and its metadata."""
    sdir = DATA_DIR / sid.replace(":", "_") / lev
    w = sr.load_rpdmb(sdir / "Strain_N2.h5", sdir / "Strain_N2.json", check_md5=False)
    meta = json.loads((sdir / "metadata.json").read_text())
    t = w["t"]
    amp = np.sqrt(np.sum(np.abs(w["modes"]) ** 2, axis=1))
    imax = int(np.argmax(amp))
    # Sub-sample parabolic refinement of peak norm time for independent alignment
    if 0 < imax < len(t) - 1:
        y0, y1, y2 = amp[imax - 1], amp[imax], amp[imax + 1]
        den = y0 - 2.0 * y1 + y2
        if abs(den) > 0:
            # approximate local uniform step
            dt_loc = 0.5 * (t[imax + 1] - t[imax - 1])
            t_peak = float(t[imax] + np.clip(0.5 * (y0 - y2) / den, -0.5, 0.5) * dt_loc)
        else:
            t_peak = float(t[imax])
    else:
        t_peak = float(t[imax])

    t_rel = float(meta.get("relaxation_time", t[0] + 400.0))
    if align_to_peak:
        t = t - t_peak
        t_rel = t_rel - t_peak

    m1 = float(meta.get("reference_mass1") or meta.get("initial_mass1"))
    m2 = float(meta.get("reference_mass2") or meta.get("initial_mass2"))
    if m1 >= m2:
        q = m1 / m2
        s1 = list(meta.get("reference_dimensionless_spin1") or [0.0, 0.0, 0.0])
        s2 = list(meta.get("reference_dimensionless_spin2") or [0.0, 0.0, 0.0])
    else:
        q = m2 / m1
        s1 = list(meta.get("reference_dimensionless_spin2") or [0.0, 0.0, 0.0])
        s2 = list(meta.get("reference_dimensionless_spin1") or [0.0, 0.0, 0.0])
    eta = q / ((1.0 + q) ** 2)
    chi_eff = (q * s1[2] + s2[2]) / (1.0 + q)
    chi1p = math.hypot(s1[0], s1[1])
    chi2p = math.hypot(s2[0], s2[1])
    ecc = meta.get("reference_eccentricity")
    ecc_val = float(ecc) if isinstance(ecc, (int, float)) else None

    # Compute post-relaxation orbits to merger from h22
    h22 = w["modes"][:, sr.mode_index(2, 2, w["ell_min"])]
    mp = (t >= t_rel) & (t <= 0.0)
    if np.sum(mp) > 5:
        ph = np.unwrap(np.angle(h22[mp]))
        n_orbits = float(abs(ph[-1] - ph[0]) / (4.0 * math.pi))
    else:
        n_orbits = 0.0

    # End time: peak + 0.6*(t_end - t_peak) capped at +150M (well past ringdown, avoids late noise)
    t_end_rec = min(float(t[-1]), max(80.0, min(150.0, 0.85 * float(t[-1]))))

    return {
        "sid": sid,
        "lev": lev,
        "t": t,
        "modes": w["modes"],
        "ell_min": w["ell_min"],
        "ell_max": w["ell_max"],
        "t_peak_orig": t_peak,
        "t_rel": t_rel,
        "t_end_rec": t_end_rec,
        "q": q,
        "eta": eta,
        "s1": s1,
        "s2": s2,
        "chi_eff": chi_eff,
        "chi1p": chi1p,
        "chi2p": chi2p,
        "ecc": ecc_val,
        "n_orbits": n_orbits,
        "remnant_mass": meta.get("remnant_mass"),
        "remnant_spin": meta.get("remnant_dimensionless_spin"),
    }


def choose_grid_params(M_det: float, t_start_M: float, t_end_M: float, dt_M_target: float = 0.5, dt_cap_sec: float = 5.0, pad_factor: int = 2):
    """Select uniform time step dt_sec, signal window [t0, t0+n_sig*dt], and nfft."""
    t_unit = lt.mass_time_sec(M_det)
    # Keep Nyquist well above ell=8 ringdown (Mf ~ 0.35 -> dt/M <= 0.5 gives Mf_Nyq = 1.0)
    # Also ensure dt_sec <= dt_cap_sec (5s -> f_Nyq = 0.1 Hz, covering full LISA band)
    dt_sec = min(dt_M_target * t_unit, dt_cap_sec)
    # Also ensure dt_sec >= 0.05s to keep extreme M=1e5 arrays compact if needed
    ts_sec = t_start_M * t_unit
    te_sec = t_end_M * t_unit
    n_sig = max(64, int(math.ceil((te_sec - ts_sec) / dt_sec)))
    n_pad = int(math.ceil(12.0 * lt.L_SEC / dt_sec))
    n_tot = n_sig + 2 * n_pad
    nfft = int(2 ** math.ceil(math.log2(max(n_tot * pad_factor, 256))))
    return dt_sec, ts_sec, n_sig, nfft


def eval_tdi_fft(
    sim: Dict,
    M_det: float,
    dL: float,
    iota: float,
    phi0: float,
    lam: float,
    beta: float,
    psi: float,
    dt_sec: float,
    t0_grid_sec: float,
    n_sig: int,
    nfft: int,
    t_start_M: float,
    t_end_M: float,
    taper_left_M: float = 300.0,
    taper_right_M: float = 30.0,
    use_ell_max: int = 8,
    generation: int = 2,
    orbiting: bool = False,
) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    h_c = sr.evaluate_strain(sim["modes"], iota, phi0, sim["ell_min"], sim["ell_max"], use_ell_max=use_ell_max)
    freqs, tdi_f, _ = lt.build_tapered_tdi_fft(
        sim["t"], h_c, M_det, dL, lam, beta, psi, dt_sec,
        t_start_M=t_start_M, t_end_M=t_end_M,
        taper_left_M=taper_left_M, taper_right_M=taper_right_M,
        generation=generation, orbiting=orbiting,
        nfft_fixed=nfft, t0_grid_sec=t0_grid_sec, n_sig_fixed=n_sig,
    )
    return freqs, tdi_f


# ---------------------------------------------------------------------------
# Tangent-space Fisher matrix, Cutler-Vallisneri bias, & nonlinear 8D fit
# ---------------------------------------------------------------------------
def build_mask(freqs: np.ndarray, f_min: float = 5e-5, f_max: float = 0.1, generation: int = 2, null_guard: float = 1e-2) -> np.ndarray:
    m = (freqs >= f_min) & (freqs <= f_max)
    x = freqs / lt.F_STAR
    m &= np.abs(np.sin(x)) > null_guard
    if generation == 2:
        m &= np.abs(np.sin(2.0 * x)) > null_guard
    return m


def inner_vec(a: Dict[str, np.ndarray], b: Dict[str, np.ndarray], psd: Dict[str, np.ndarray], mask: np.ndarray, df: float, channels: Tuple[str, ...]) -> float:
    val = 0.0
    for ch in channels:
        S = psd[ch][mask]
        g = S > 0.0
        val += float(4.0 * df * np.sum(np.real(a[ch][mask][g] * np.conj(b[ch][mask][g])) / S[g]))
    return val


def whiten_stack(h_f: Dict[str, np.ndarray], psd: Dict[str, np.ndarray], mask: np.ndarray, df: float, channels: Tuple[str, ...]) -> np.ndarray:
    """Pack noise-whitened complex array so vdot(w1, w2).real == inner_vec(h1, h2)."""
    parts = []
    scale = math.sqrt(4.0 * df)
    for ch in channels:
        S = psd[ch][mask]
        inv_s = np.where(S > 0.0, scale / np.sqrt(np.maximum(S, 1e-300)), 0.0)
        parts.append(h_f[ch][mask] * inv_s)
    return np.concatenate(parts)


def compute_exact_8d_jacobian(
    sim: Dict,
    h0_f: Dict[str, np.ndarray],
    freqs: np.ndarray,
    psd: Dict[str, np.ndarray],
    mask: np.ndarray,
    M_det: float,
    dL: float,
    angles: Dict[str, float],
    dt_sec: float,
    t0_grid_sec: float,
    n_sig: int,
    nfft: int,
    t_start_M: float,
    t_end_M: float,
    taper_left_M: float = 300.0,
    taper_right_M: float = 30.0,
    use_ell_max: int = 8,
    generation: int = 2,
    orbiting: bool = False,
    channels: Tuple[str, ...] = ("A", "E", "T"),
) -> np.ndarray:
    """Return whitened Jacobian matrix J of shape (N_white, 8) for exact NR params:
    [lnM, lndL, tc, phi0, iota, psi, lam, beta]."""
    df = freqs[1] - freqs[0]
    cols = []

    def eval_w(M_v=M_det, dL_v=dL, **ang_over):
        a = dict(angles)
        a.update(ang_over)
        _, tf = eval_tdi_fft(
            sim, M_v, dL_v, a["iota"], a["phi0"], a["lam"], a["beta"], a["psi"],
            dt_sec, t0_grid_sec, n_sig, nfft, t_start_M, t_end_M,
            taper_left_M=taper_left_M, taper_right_M=taper_right_M,
            use_ell_max=use_ell_max, generation=generation, orbiting=orbiting,
        )
        return whiten_stack(tf, psd, mask, df, channels)

    # 1. lnM (forward FD, step 1e-5 — matches centered FD to <1e-5 and 2x faster)
    w0 = whiten_stack(h0_f, psd, mask, df, channels)
    eps_M = 1e-5
    cols.append((eval_w(M_v=M_det * math.exp(eps_M)) - w0) / eps_M)
    # 2. lndL (exact analytic!)
    cols.append(-w0)
    # 3. tc (exact analytic Fourier shift: d/dtc exp(-2pi i f tc) = -2pi i f)
    dh_tc = {ch: (-2j * math.pi * freqs) * h0_f[ch] for ch in channels}
    cols.append(whiten_stack(dh_tc, psd, mask, df, channels))
    # 4-8. phi0, iota, psi, lam, beta (forward FD, step 1e-5 rad)
    eps_a = 1e-5
    for name in ("phi0", "iota", "psi", "lam", "beta"):
        cols.append((eval_w(**{name: angles[name] + eps_a}) - w0) / eps_a)
    return np.column_stack(cols)


def compute_intrinsic_3d_jacobian(
    sim: Dict,
    freqs: np.ndarray,
    psd: Dict[str, np.ndarray],
    mask: np.ndarray,
    M_det: float,
    dL: float,
    angles: Dict[str, float],
    dt_sec: float,
    t0_grid_sec: float,
    n_sig: int,
    nfft: int,
    t_start_M: float,
    t_end_M: float,
    taper_left_M: float = 300.0,
    taper_right_M: float = 30.0,
    use_ell_max: int = 8,
    generation: int = 2,
    orbiting: bool = False,
    channels: Tuple[str, ...] = ("A", "E", "T"),
) -> np.ndarray:
    """Compute whitened Jacobian (N_white, 3) for [eta, chi_s, chi_a] using 3.5PN derivatives
    applied per (ell, m) harmonic mode and passed through exact LISA TDI-2.0 response."""
    df = freqs[1] - freqs[0]
    t_unit = lt.mass_time_sec(M_det)
    h_unit = lt.strain_scale(M_det, dL)
    t_sec = sim["t"] * t_unit
    ts = max(t_sec[0], t_start_M * t_unit)
    te = min(t_sec[-1], t_end_M * t_unit)
    t_sig = t0_grid_sec + np.arange(n_sig, dtype=np.float64) * dt_sec
    in_seg = (t_sig >= ts) & (t_sig <= te)
    win = np.zeros(n_sig, dtype=np.float64)
    if np.any(in_seg):
        win[in_seg] = lt.asym_taper(t_sig[in_seg], taper_left_M * t_unit, taper_right_M * t_unit)
    n_pad = int(math.ceil(12.0 * lt.L_SEC / dt_sec))
    n_tot = n_sig + 2 * n_pad
    t_grid = t_sig[0] + (np.arange(n_tot, dtype=np.float64) - n_pad) * dt_sec
    phase_ramp = np.exp(-2j * math.pi * freqs * t_grid[0])

    # Exact linearity speedup: group (ell, m) modes by (|m|, dlna_eta_key) before calling TDI!
    # Reduces ~55 TDI evaluations per (sim, M) to ~8-12 with zero approximation (exact to 1e-15).
    from scipy.interpolate import CubicSpline
    ell_top = min(sim["ell_max"], use_ell_max)
    grouped_h: Dict[Tuple[int, float], np.ndarray] = {}
    for ell in range(sim["ell_min"], ell_top + 1):
        for m in range(-ell, ell + 1):
            if m == 0:
                continue
            ylm = sr.spin_weighted_ylm(-2, ell, m, angles["iota"], angles["phi0"])
            h_m = sim["modes"][:, sr.mode_index(ell, m, sim["ell_min"])] * ylm
            if np.max(np.abs(h_m)) < 1e-7:
                continue
            dlna = round(pdv.mode_amp_dlog_deta(ell, m, sim["eta"]), 10)
            key = (abs(m), dlna)
            if key in grouped_h:
                grouped_h[key] = grouped_h[key] + h_m
            else:
                grouped_h[key] = h_m.copy()

    # Build intrinsic derivatives directly from grouped TDI FFTs
    d_int = {k: {ch: np.zeros(len(freqs), dtype=np.complex128) for ch in channels} for k in ("eta", "chi_s", "chi_a")}
    dpsi_cache: Dict[int, Dict[str, np.ndarray]] = {}
    for (am, dlna_eta), h_g in grouped_h.items():
        sr_c = CubicSpline(t_sec, h_g.real, bc_type="natural", extrapolate=False)(t_sig)
        si_c = CubicSpline(t_sec, h_g.imag, bc_type="natural", extrapolate=False)(t_sig)
        sr_c = np.where(np.isfinite(sr_c), sr_c, 0.0) * h_unit * win
        si_c = np.where(np.isfinite(si_c), si_c, 0.0) * h_unit * win
        hp_g = np.zeros(n_tot, dtype=np.float64)
        hx_g = np.zeros(n_tot, dtype=np.float64)
        hp_g[n_pad:n_pad + n_sig] = sr_c
        hx_g[n_pad:n_pad + n_sig] = -si_c
        tdi_m = lt.compute_tdi_time_domain(
            t_grid, hp_g, hx_g, angles["lam"], angles["beta"], angles["psi"],
            generation=generation, orbiting=orbiting,
        )
        if am not in dpsi_cache:
            dpsi_cache[am] = pdv.taylorf2_psi22_dtheta(freqs * (2.0 / am), t_unit, sim["eta"], sim["s1"][2], sim["s2"][2])
        dpsi = dpsi_cache[am]
        factor = 0.5 * am
        for k in ("eta", "chi_s", "chi_a"):
            mult = -1j * factor * dpsi[k]
            if k == "eta":
                mult = mult + dlna_eta
            for ch in channels:
                ch_f = dt_sec * np.fft.rfft(tdi_m[ch], n=nfft) * phase_ramp
                d_int[k][ch] += mult * ch_f

    cols = [whiten_stack(d_int[k], psd, mask, df, channels) for k in ("eta", "chi_s", "chi_a")]
    return np.column_stack(cols)


def project_cutler_vallisneri(
    J: np.ndarray,
    dh_w: np.ndarray,
    names: List[str],
    rel_tol: float = 1e-10,
) -> Dict:
    """Solve weighted least-squares min ||dh_w - J dtheta||_2^2 via normalized SVD.

    Normalizes columns of J to unit norm before SVD so parameters of wildly different
    units (e.g. tc in seconds vs lnM) have well-conditioned Fisher inversion.
    Returns residual norm^2, mismatch, rank, condition number, and |dtheta|/sigma.
    """
    n_p = J.shape[1]
    norms = np.linalg.norm(J, axis=0)
    active = norms > 1e-30
    Jn = np.zeros_like(J)
    Jn[:, active] = J[:, active] / norms[active]
    # Real inner product matrix Gamma_n = Re(Jn^H Jn)
    Gn = np.real(Jn.conj().T @ Jn)
    rhs_n = np.real(Jn.conj().T @ dh_w)

    eigvals, eigvecs = np.linalg.eigh(Gn)
    emax = float(np.max(eigvals)) if eigvals.size else 0.0
    keep = eigvals > rel_tol * max(emax, 1e-30)
    rank = int(np.sum(keep))
    cond = float(emax / np.min(eigvals[keep])) if rank > 0 else float("inf")

    Ginv_n = (eigvecs[:, keep] / eigvals[keep]) @ eigvecs[:, keep].T
    dtheta_n = Ginv_n @ rhs_n
    # Residual in whitened space
    res_w = dh_w - Jn @ dtheta_n
    res_norm2 = float(np.real(np.vdot(res_w, res_w)))
    # Unnormalized dtheta & 1-sigma marginalized uncertainties
    sigma_n = np.sqrt(np.maximum(np.diag(Ginv_n), 0.0))
    bias_sigma = {}
    dtheta = {}
    sigma = {}
    for i, nm in enumerate(names):
        if active[i] and sigma_n[i] > 0:
            bias_sigma[nm] = float(abs(dtheta_n[i]) / sigma_n[i])
            dtheta[nm] = float(dtheta_n[i] / norms[i])
            sigma[nm] = float(sigma_n[i] / norms[i])
        else:
            bias_sigma[nm] = 0.0
            dtheta[nm] = 0.0
            sigma[nm] = float("inf")
    return {
        "res_norm2": res_norm2,
        "rank": rank,
        "n_params": n_p,
        "cond_norm": cond,
        "dtheta": dtheta,
        "sigma": sigma,
        "bias_sigma": bias_sigma,
        "max_bias_sigma": max(bias_sigma.values()) if bias_sigma else 0.0,
    }


def _wrap_pi(a: float) -> float:
    return (a + math.pi) % (2.0 * math.pi) - math.pi


def _wrap_pi_half(a: float) -> float:
    return (a + 0.5 * math.pi) % math.pi - 0.5 * math.pi


def eval_exact_8d_residual(
    sim_lo: Dict,
    h_hi_w: np.ndarray,
    freqs: np.ndarray,
    psd: Dict[str, np.ndarray],
    mask: np.ndarray,
    M_det: float,
    dL: float,
    dt_sec: float,
    t0_grid_sec: float,
    n_sig: int,
    nfft: int,
    t_start_M: float,
    t_end_M: float,
    xv: np.ndarray,
    taper_left_M: float = 300.0,
    taper_right_M: float = 30.0,
    use_ell_max: int = 8,
    generation: int = 2,
    orbiting: bool = False,
    channels: Tuple[str, ...] = ("A", "E", "T"),
):
    """Evaluate exact TDI-2.0 whitened residual ||h_hi - alpha * h_lo(xv)||^2 at 7D vector xv."""
    df = freqs[1] - freqs[0]
    f_stack = np.concatenate([freqs[mask] for _ in channels])
    Mv = M_det * math.exp(float(np.clip(xv[0], -0.2, 0.2)))
    _, tf = eval_tdi_fft(
        sim_lo, Mv, dL, xv[3], xv[2], xv[5], xv[6], xv[4],
        dt_sec, t0_grid_sec, n_sig, nfft, t_start_M, t_end_M,
        taper_left_M=taper_left_M, taper_right_M=taper_right_M,
        use_ell_max=use_ell_max, generation=generation, orbiting=orbiting,
    )
    hw = whiten_stack(tf, psd, mask, df, channels) * np.exp(-2j * math.pi * f_stack * xv[1])
    hh = float(np.real(np.vdot(hw, hw)))
    hd = float(np.real(np.vdot(hw, h_hi_w)))
    alpha = hd / max(hh, 1e-300)
    res = h_hi_w - alpha * hw
    err2 = float(np.real(np.vdot(res, res)))
    return err2, alpha, hw, res


def optimize_exact_8d_nonlinear(
    sim_hi: Dict,
    sim_lo: Dict,
    h_hi_w: np.ndarray,
    freqs: np.ndarray,
    psd: Dict[str, np.ndarray],
    mask: np.ndarray,
    M_det: float,
    dL: float,
    angles: Dict[str, float],
    dt_sec: float,
    t0_grid_sec: float,
    n_sig: int,
    nfft: int,
    t_start_M: float,
    t_end_M: float,
    dtheta_init: Dict[str, float],
    taper_left_M: float = 300.0,
    taper_right_M: float = 30.0,
    use_ell_max: int = 8,
    generation: int = 2,
    orbiting: bool = False,
    channels: Tuple[str, ...] = ("A", "E", "T"),
    max_iters: int = 12,
    J8_hi: np.ndarray | None = None,
    best_dt_fft: float = 0.0,
    best_dphi_fft: float = 0.0,
    extra_inits: List[np.ndarray] | None = None,
    polish_iters: int | None = None,
) -> Dict:
    """Exact damped Gauss-Newton / Levenberg-Marquardt minimization of ||h_hi - alpha * h_lo(theta_8)||^2.

    Starts from a wide set of candidates covering both orbital-phase parities (phi0 and phi0 + pi,
    needed whenever odd-m higher harmonics flip sign across half-orbit dephasing), unshifted,
    FFT (dt, +-0.5*dphi + {0, pi}) alignments, CV step (+ {0, pi}), and rescaled neighboring-mass
    solutions (extra_inits + {0, pi}). Scales tc step limits with M_det and uses adaptive LM damping
    in both Phase 1 (chord J8_hi) and Phase 2 (fresh forward-FD Jacobian).
    """
    df = freqs[1] - freqs[0]
    norm_hi2 = float(np.real(np.vdot(h_hi_w, h_hi_w)))
    f_m = freqs[mask]
    f_stack = np.concatenate([f_m for _ in channels])
    t_unit = lt.mass_time_sec(M_det)
    if polish_iters is None:
        polish_iters = 2 if nfft >= (1 << 20) else 4

    def eval_res(xv):
        Mv = M_det * math.exp(float(np.clip(xv[0], -0.2, 0.2)))
        _, tf = eval_tdi_fft(
            sim_lo, Mv, dL, xv[3], xv[2], xv[5], xv[6], xv[4],
            dt_sec, t0_grid_sec, n_sig, nfft, t_start_M, t_end_M,
            taper_left_M=taper_left_M, taper_right_M=taper_right_M,
            use_ell_max=use_ell_max, generation=generation, orbiting=orbiting,
        )
        hw = whiten_stack(tf, psd, mask, df, channels) * np.exp(-2j * math.pi * f_stack * xv[1])
        hh = float(np.real(np.vdot(hw, hw)))
        hd = float(np.real(np.vdot(hw, h_hi_w)))
        alpha = hd / max(hh, 1e-300)
        res = h_hi_w - alpha * hw
        err2 = float(np.real(np.vdot(res, res)))
        return err2, alpha, hw, res

    # Build wide starting set (including phi0 + pi parity partner and rescaled neighboring-mass solutions)
    base_x = np.array([0.0, 0.0, angles["phi0"], angles["iota"], angles["psi"], angles["lam"], angles["beta"]], dtype=np.float64)
    raw_cands: List[np.ndarray] = []
    if extra_inits:
        for ex in extra_inits:
            ex_arr = np.asarray(ex, dtype=np.float64).copy()
            ex_arr[3] = float(np.clip(ex_arr[3], 0.02, math.pi - 0.02))
            ex_arr[6] = float(np.clip(ex_arr[6], -0.5 * math.pi + 0.02, 0.5 * math.pi - 0.02))
            raw_cands.append(ex_arr)
            ex_pi = ex_arr.copy()
            ex_pi[2] += math.pi
            raw_cands.append(ex_pi)
    raw_cands.append(base_x)
    raw_cands.append(base_x + np.array([0.0, 0.0, math.pi, 0.0, 0.0, 0.0, 0.0]))
    for sgn_t in (-1.0, 1.0):
        for sgn_p in (-0.5, 0.5):
            for pshift in (0.0, math.pi):
                raw_cands.append(np.array([
                    0.0, sgn_t * best_dt_fft, angles["phi0"] + sgn_p * best_dphi_fft + pshift,
                    angles["iota"], angles["psi"], angles["lam"], angles["beta"],
                ], dtype=np.float64))
    if dtheta_init:
        tc_clip_init = max(500.0, 200.0 * t_unit)
        for pshift in (0.0, math.pi):
            raw_cands.append(np.array([
                float(np.clip(dtheta_init.get("lnM", 0.0), -0.05, 0.05)),
                float(np.clip(dtheta_init.get("tc", 0.0), -tc_clip_init, tc_clip_init)),
                float(angles["phi0"] + np.clip(dtheta_init.get("phi0", 0.0), -1.0, 1.0) + pshift),
                float(np.clip(angles["iota"] + np.clip(dtheta_init.get("iota", 0.0), -0.5, 0.5), 0.02, math.pi - 0.02)),
                float(angles["psi"] + np.clip(dtheta_init.get("psi", 0.0), -1.0, 1.0)),
                float(angles["lam"] + np.clip(dtheta_init.get("lam", 0.0), -0.5, 0.5)),
                float(np.clip(angles["beta"] + np.clip(dtheta_init.get("beta", 0.0), -0.5, 0.5), -0.5 * math.pi + 0.02, 0.5 * math.pi - 0.02)),
            ], dtype=np.float64))

    # Deduplicate near-identical candidates
    cands: List[np.ndarray] = []
    for cx in raw_cands:
        is_dup = False
        for prev in cands:
            if (
                abs(cx[0] - prev[0]) < 1e-5
                and abs(cx[1] - prev[1]) < max(0.05, 0.05 * t_unit)
                and abs(_wrap_pi(cx[2] - prev[2])) < 0.02
                and abs(cx[3] - prev[3]) < 0.01
                and abs(_wrap_pi_half(cx[4] - prev[4])) < 0.01
                and abs(_wrap_pi(cx[5] - prev[5])) < 0.01
                and abs(cx[6] - prev[6]) < 0.01
            ):
                is_dup = True
                break
        if not is_dup:
            cands.append(cx)

    evals = []
    for cx in cands:
        e_c, a_c, hw_c, r_c = eval_res(cx)
        evals.append((e_c, a_c, hw_c, r_c, cx.copy()))
    evals.sort(key=lambda t: t[0])

    # Optimize from the best candidate, plus a 2nd distinct basin when genuinely different and competitive
    # (skip identical-energy parity twins on equal-mass runs, and skip 2nd start on huge FFTs when already converged)
    starts = [evals[0]]
    e0 = evals[0][0]
    mm0 = e0 / max(2.0 * norm_hi2, 1e-300)
    if (nfft < (1 << 20) and mm0 > 5e-5) or mm0 > 1e-3:
        for ev in evals[1:]:
            dphi = abs(_wrap_pi(ev[4][2] - starts[0][4][2]))
            dlnM = abs(ev[4][0] - starts[0][4][0])
            not_exact_twin = abs(ev[0] - e0) > 1e-3 * max(e0, 1e-300)
            if not_exact_twin and (dphi > 0.8 or dlnM > 2e-4) and (ev[0] < 5.0 * e0 or (mm0 > 1e-3 and nfft <= (1 << 19))):
                starts.append(ev)
                break

    tc_clip1 = max(1000.0, 500.0 * t_unit)
    tc_clip2 = max(200.0, 200.0 * t_unit)

    if J8_hi is not None:
        nrms_hi = np.linalg.norm(J8_hi, axis=0)
        act_hi = nrms_hi > 1e-30
        Jn_hi = np.zeros_like(J8_hi)
        Jn_hi[:, act_hi] = J8_hi[:, act_hi] / nrms_hi[act_hi]
        G_hi = np.real(Jn_hi.conj().T @ Jn_hi)
    else:
        nrms_hi = act_hi = Jn_hi = G_hi = None

    overall_best = None
    for (best_err2, best_alpha, best_hw, best_res, best_x) in starts:
        # Phase 1: fast quasi-Newton using precomputed J8_hi (0 extra FD calls per iter!)
        if J8_hi is not None:
            lam_lm = 1e-3
            for _ in range(max_iters):
                g = np.real(Jn_hi.conj().T @ best_res)
                G_lm = G_hi + lam_lm * np.diag(np.maximum(np.diag(G_hi), 1e-6))
                step_n = np.linalg.pinv(G_lm, rcond=1e-10) @ g
                step = np.where(act_hi, step_n / np.maximum(nrms_hi, 1e-30), 0.0)
                dx7 = np.array([
                    np.clip(step[0], -0.05, 0.05),
                    np.clip(step[2], -tc_clip1, tc_clip1),
                    np.clip(step[3], -0.8, 0.8),
                    np.clip(step[4], -0.3, 0.3),
                    np.clip(step[5], -0.5, 0.5),
                    np.clip(step[6], -0.3, 0.3),
                    np.clip(step[7], -0.3, 0.3),
                ])
                cand = best_x + dx7
                cand[3] = float(np.clip(cand[3], 0.02, math.pi - 0.02))
                cand[6] = float(np.clip(cand[6], -0.5 * math.pi + 0.02, 0.5 * math.pi - 0.02))
                e_new, a_new, hw_new, r_new = eval_res(cand)
                if e_new < best_err2:
                    rel_imp = (best_err2 - e_new) / max(best_err2, 1e-300)
                    best_err2, best_alpha, best_hw, best_res, best_x = e_new, a_new, hw_new, r_new, cand
                    lam_lm = max(lam_lm * 0.3, 1e-8)
                    if rel_imp < 1e-5:
                        break
                else:
                    lam_lm *= 5.0
                    if lam_lm > 1e4:
                        break

        # Phase 2: fresh forward-FD Levenberg-Marquardt polish iterations at best_x
        eps = 1e-5
        lam_lm = 1e-4
        for _ in range(polish_iters):
            cols = []
            _, _, hwp, _ = eval_res(best_x + np.array([eps, 0, 0, 0, 0, 0, 0]))
            cols.append(best_alpha * (hwp - best_hw) / eps)
            cols.append(-best_alpha * best_hw)
            cols.append(best_alpha * (-2j * math.pi * f_stack) * best_hw)
            for j in (2, 3, 4, 5, 6):
                dx = np.zeros(7); dx[j] = eps
                _, _, hwp, _ = eval_res(best_x + dx)
                cols.append(best_alpha * (hwp - best_hw) / eps)
            J = np.column_stack(cols)
            nrms = np.linalg.norm(J, axis=0)
            act = nrms > 1e-30
            Jn = np.zeros_like(J); Jn[:, act] = J[:, act] / nrms[act]
            G = np.real(Jn.conj().T @ Jn)
            g = np.real(Jn.conj().T @ best_res)
            accepted = False
            rel_imp = 0.0
            for _tr in range(5):
                G_lm = G + lam_lm * np.diag(np.maximum(np.diag(G), 1e-6))
                step_n = np.linalg.pinv(G_lm, rcond=1e-10) @ g
                step = np.where(act, step_n / np.maximum(nrms, 1e-30), 0.0)
                dx7 = np.array([
                    np.clip(step[0], -0.05, 0.05),
                    np.clip(step[2], -tc_clip2, tc_clip2),
                    np.clip(step[3], -0.8, 0.8),
                    np.clip(step[4], -0.3, 0.3),
                    np.clip(step[5], -0.5, 0.5),
                    np.clip(step[6], -0.3, 0.3),
                    np.clip(step[7], -0.3, 0.3),
                ])
                cand = best_x + dx7
                cand[3] = float(np.clip(cand[3], 0.02, math.pi - 0.02))
                cand[6] = float(np.clip(cand[6], -0.5 * math.pi + 0.02, 0.5 * math.pi - 0.02))
                e_new, a_new, hw_new, r_new = eval_res(cand)
                if e_new < best_err2:
                    rel_imp = (best_err2 - e_new) / max(best_err2, 1e-300)
                    best_err2, best_alpha, best_hw, best_res, best_x = e_new, a_new, hw_new, r_new, cand
                    lam_lm = max(lam_lm * 0.3, 1e-8)
                    accepted = True
                    break
                else:
                    lam_lm *= 5.0
            if not accepted or rel_imp < 1e-4:
                break

        if overall_best is None or best_err2 < overall_best[0]:
            overall_best = (best_err2, best_alpha, best_hw, best_res, best_x.copy())

    best_err2, best_alpha, best_hw, best_res, best_x = overall_best
    # Enforce physical alpha > 0 via exact polarization symmetry psi -> psi + pi/2 (flips sign of h_+, h_x)
    if best_alpha < 0.0:
        best_x = best_x.copy()
        best_x[4] += 0.5 * math.pi
        best_alpha = -best_alpha
        best_hw = -best_hw

    # For identical-component binaries (m1=m2 and s1=s2), phi0 -> phi0 + pi is an exact
    # particle-exchange symmetry (odd-m modes vanish), so physical dphi0 has period pi.
    identical_bin = (
        abs(sim_hi["q"] - 1.0) < 1e-3
        and math.sqrt(sum((a - b) ** 2 for a, b in zip(sim_hi["s1"], sim_hi["s2"]))) < 1e-2
    )
    dphi0_phys = _wrap_pi_half(best_x[2] - angles["phi0"]) if identical_bin else _wrap_pi(best_x[2] - angles["phi0"])

    mm_nl = best_err2 / max(2.0 * norm_hi2, 1e-300)
    return {
        "M_extM_nl": float(mm_nl),
        "res_norm2_nl": float(best_err2),
        "res_w_nl": best_res,
        "alpha": float(best_alpha),
        "best_x": best_x.copy(),
        "best_dtheta": {
            "lnM": float(best_x[0]),
            "lndL": float(-math.log(max(best_alpha, 1e-30))),
            "tc": float(best_x[1]),
            "phi0": float(dphi0_phys),
            "iota": float(best_x[3] - angles["iota"]),
            "psi": float(_wrap_pi_half(best_x[4] - angles["psi"])),
            "lam": float(_wrap_pi(best_x[5] - angles["lam"])),
            "beta": float(best_x[6] - angles["beta"]),
        },
    }


# ---------------------------------------------------------------------------
# Stage A: Marsat (2026) benchmark + numerical convergence table
# ---------------------------------------------------------------------------
def run_stage_a():
    print("\n=== STAGE A: Marsat Benchmark & Numerical Convergence ===", flush=True)
    marsat_refs = [
        ("SXS:BBH:3984", "Lev4", 2458.1, 6263.7),
        ("SXS:BBH:2265", "Lev3", 2046.9, 4850.7),
        ("SXS:BBH:2128", "Lev4", 2504.5, 7986.4),
        ("SXS:BBH:2160", "Lev4", 2331.7, 7640.4),
    ]
    bench = []
    for sid, lev, ref6, ref7 in marsat_refs:
        sim = load_sim_lev(sid, lev)
        for M, dt, T_M, ref in [(1e6, 2.5, 6215.1, ref6), (1e7, 5.0, 1663.1, ref7)]:
            t_unit = lt.mass_time_sec(M)
            t_end_M = min(sim["t_end_rec"], 150.0)
            t_start_M = max(sim["t"][0], t_end_M - T_M)
            n_sig = int(math.ceil((t_end_M - t_start_M) * t_unit / dt))
            n_pad = int(math.ceil(12.0 * lt.L_SEC / dt))
            nfft = int(2 ** math.ceil(math.log2((n_sig + 2 * n_pad) * 2)))
            f, tf2 = eval_tdi_fft(sim, M, DL_REF, STD_ANGLES["iota"], STD_ANGLES["phi0"],
                                  STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                                  dt, t_start_M * t_unit, n_sig, nfft, t_start_M, t_end_M,
                                  taper_left_M=300.0, taper_right_M=30.0, use_ell_max=4, generation=2)
            _, tf1 = eval_tdi_fft(sim, M, DL_REF, STD_ANGLES["iota"], STD_ANGLES["phi0"],
                                  STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                                  dt, t_start_M * t_unit, n_sig, nfft, t_start_M, t_end_M,
                                  taper_left_M=300.0, taper_right_M=30.0, use_ell_max=4, generation=1)
            p2_no = lt.lisa_tdi_psd(f, generation=2, include_foreground=False)
            p2_fg = lt.lisa_tdi_psd(f, generation=2, include_foreground=True, T_obs_yr=4.0)
            p1_no = lt.lisa_tdi_psd(f, generation=1, include_foreground=False)
            s2_no = lt.tdi_snr(f, tf2, p2_no, f_min=1e-5, f_max=0.1, channels=("A", "E"), generation=2)
            s1_no = lt.tdi_snr(f, tf1, p1_no, f_min=1e-5, f_max=0.1, channels=("A", "E"), generation=1)
            s2_t = lt.tdi_snr(f, tf2, p2_no, f_min=1e-5, f_max=0.1, channels=("T",), generation=2)
            s2_aet_fg = lt.tdi_snr(f, tf2, p2_fg, f_min=1e-5, f_max=0.1, channels=("A", "E", "T"), generation=2)
            row = {
                "sxs_id": sid, "lev": lev, "M_det": M, "marsat_snr": ref,
                "our_tdi2_AE_nofg": s2_no, "our_tdi1_AE_nofg": s1_no,
                "our_tdi2_T_nofg": s2_t, "our_tdi2_AET_fg4yr": s2_aet_fg,
                "ratio_tdi2_nofg_to_marsat": s2_no / ref,
                "tdi2_vs_tdi1_rel": abs(s2_no - s1_no) / s1_no,
            }
            bench.append(row)
            print(f"  {sid} M={M:.0e}: TDI2={s2_no:.1f} TDI1={s1_no:.1f} T={s2_t:.1f} Marsat={ref:.1f} ratio={s2_no/ref:.4f} fg={s2_aet_fg:.1f}", flush=True)
    (OUT_DIR / "marsat_benchmark.json").write_text(json.dumps(bench, indent=2))

    # Numerical convergence table on 3 representative sims at M=1e6 Msun
    conv = []
    conv_targets = [
        ("SXS:BBH:1154", "Lev2", "Lev3", 1.0e6),
        ("SXS:BBH:0165", "Lev2", "Lev3", 1.0e6),
        ("SXS:BBH:1110", "Lev2", "Lev3", 1.0e6),
    ]
    for sid, l_lo, l_hi, M in conv_targets:
        s_lo = load_sim_lev(sid, l_lo)
        s_hi = load_sim_lev(sid, l_hi)
        t_start = max(s_lo["t_rel"], s_hi["t_rel"])
        t_end = min(s_lo["t_end_rec"], s_hi["t_end_rec"])
        # For 1110 keep last 60k M? No, test FULL length for 1154/0165 and full length for 1110 at dt_M>=0.5!
        dt_list = [2.0, 1.0, 0.5, 0.25] if sid != "SXS:BBH:1110" else [4.0, 2.0, 1.0, 0.5]
        def eval_cfg(dt_M=0.5, pad=2, taper_L=300.0, f_min=5e-5, ng=1e-2, gen=2, chs=("A","E","T"), orb=False):
            dt_s, ts_s, n_sig, nfft = choose_grid_params(M, t_start, t_end, dt_M_target=dt_M, dt_cap_sec=5.0 if sid != "SXS:BBH:1110" else 20.0, pad_factor=pad)
            f, tf_hi = eval_tdi_fft(s_hi, M, DL_REF, STD_ANGLES["iota"], STD_ANGLES["phi0"],
                                    STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                                    dt_s, ts_s, n_sig, nfft, t_start, t_end,
                                    taper_left_M=taper_L, taper_right_M=30.0, generation=gen, orbiting=orb)
            _, tf_lo = eval_tdi_fft(s_lo, M, DL_REF, STD_ANGLES["iota"], STD_ANGLES["phi0"],
                                    STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                                    dt_s, ts_s, n_sig, nfft, t_start, t_end,
                                    taper_left_M=taper_L, taper_right_M=30.0, generation=gen, orbiting=orb)
            psd = lt.lisa_tdi_psd(f, generation=gen, include_foreground=True, T_obs_yr=4.0)
            snr = lt.tdi_snr(f, tf_hi, psd, f_min=f_min, f_max=0.1, channels=chs, null_guard=ng, generation=gen)
            mm_raw, delta = lt.tdi_mismatch_raw(f, tf_hi, tf_lo, psd, f_min=f_min, f_max=0.1, channels=chs, null_guard=ng, generation=gen)
            mm_tp, dt_b, dp_b = lt.tdi_mismatch_aligned_t_phi(f, tf_hi, tf_lo, psd, f_min=f_min, f_max=0.1, channels=chs, null_guard=ng, generation=gen)
            return {"dt_M": dt_M, "dt_sec": dt_s, "n_sig": n_sig, "nfft": nfft, "pad": pad,
                    "taper_left_M": taper_L, "f_min": f_min, "null_guard": ng, "gen": gen,
                    "channels": "".join(chs), "orbiting": orb,
                    "snr": snr, "M_raw": mm_raw, "delta_raw": delta, "M_tphi": mm_tp}

        base_dt = 0.5 if sid != "SXS:BBH:1110" else 1.0
        for dm in dt_list:
            r = eval_cfg(dt_M=dm); r["sweep"] = "dt_M"; r["sxs_id"] = sid; conv.append(r)
        for pf in [1, 2, 4]:
            r = eval_cfg(dt_M=base_dt, pad=pf); r["sweep"] = "pad_factor"; r["sxs_id"] = sid; conv.append(r)
        for tl in [150.0, 300.0, 600.0]:
            if tl < 0.35 * (t_end - t_start):
                r = eval_cfg(dt_M=base_dt, taper_L=tl); r["sweep"] = "taper_left_M"; r["sxs_id"] = sid; conv.append(r)
        for fm in [2e-5, 5e-5, 1e-4, 2e-4]:
            r = eval_cfg(dt_M=base_dt, f_min=fm); r["sweep"] = "f_min"; r["sxs_id"] = sid; conv.append(r)
        for ng in [2e-2, 1e-2, 5e-3, 1e-3]:
            r = eval_cfg(dt_M=base_dt, ng=ng); r["sweep"] = "null_guard"; r["sxs_id"] = sid; conv.append(r)
        for gen in [1, 2]:
            r = eval_cfg(dt_M=base_dt, gen=gen); r["sweep"] = "generation"; r["sxs_id"] = sid; conv.append(r)
        for chs in [("A", "E"), ("A", "E", "T")]:
            r = eval_cfg(dt_M=base_dt, chs=chs); r["sweep"] = "channels"; r["sxs_id"] = sid; conv.append(r)
        for orb in [False, True]:
            r = eval_cfg(dt_M=base_dt, orb=orb); r["sweep"] = "orbiting"; r["sxs_id"] = sid; conv.append(r)
        print(f"  Convergence sweeps done for {sid}", flush=True)
        del s_lo, s_hi; gc.collect()
    (OUT_DIR / "grid_convergence.json").write_text(json.dumps(conv, indent=2))


# ---------------------------------------------------------------------------
# Stage B: 18-sim multi-resolution survey across M_det = 1e5..1e7 Msun
# ---------------------------------------------------------------------------
def _run_stage_b_sim(sid: str, info: Dict) -> Tuple[List[Dict], Dict]:
    """Run full multi-resolution, multi-mass exact 8D NL + 11D projection survey for one SXS simulation."""
    levs = sorted(info["levs"].keys(), key=lambda s: int(s.replace("Lev", "")))
    t_wall0 = time.time()
    loaded = {lev: load_sim_lev(sid, lev) for lev in levs}
    l_max = levs[-1]
    s_max = loaded[l_max]
    t_start = max(loaded[lv]["t_rel"] for lv in levs)
    t_end = min(loaded[lv]["t_end_rec"] for lv in levs)
    dur_M = t_end - t_start
    taper_L = min(300.0, 0.08 * dur_M)
    taper_R = min(30.0, 0.02 * dur_M)

    pairs = []
    for k in range(len(levs) - 1):
        pairs.append((levs[k], l_max))
    for k in range(len(levs) - 2):
        p = (levs[k], levs[k + 1])
        if p not in pairs:
            pairs.append(p)

    print(f"[{sid}] ({info['category']}) q={s_max['q']:.2f} chi_eff={s_max['chi_eff']:.2f} c1p={s_max['chi1p']:.2f} ecc={s_max['ecc']} orb={s_max['n_orbits']:.1f} dur={dur_M:.0f}M levs={levs}", flush=True)

    orb = False
    chs = ("A", "E", "T")
    mcache: Dict[float, Dict] = {}
    for M in MASSES_DEFAULT:
        dt_M_t = 0.5
        if dur_M / dt_M_t > 120000:
            dt_M_t = dur_M / 120000.0
        dt_cap = 5.0 if M >= 1e6 else 2.5
        dt_s, ts_s, n_sig, nfft = choose_grid_params(M, t_start, t_end, dt_M_target=dt_M_t, dt_cap_sec=dt_cap, pad_factor=2)
        if nfft > (1 << 19):
            dt_s, ts_s, n_sig, nfft = choose_grid_params(M, t_start, t_end, dt_M_target=dt_M_t, dt_cap_sec=dt_cap, pad_factor=1)

        f, tf_max = eval_tdi_fft(
            s_max, M, DL_REF, STD_ANGLES["iota"], STD_ANGLES["phi0"],
            STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
            dt_s, ts_s, n_sig, nfft, t_start, t_end,
            taper_left_M=taper_L, taper_right_M=taper_R,
            use_ell_max=8, generation=2, orbiting=orb,
        )
        df = f[1] - f[0]
        psd_fg = lt.lisa_tdi_psd(f, generation=2, include_foreground=True, T_obs_yr=4.0)
        psd_no = lt.lisa_tdi_psd(f, generation=2, include_foreground=False)
        mask = build_mask(f, f_min=5e-5, f_max=0.1, generation=2, null_guard=1e-2)
        snr_no = lt.tdi_snr(f, tf_max, psd_no, f_min=5e-5, f_max=0.1, channels=chs, generation=2)

        J8 = compute_exact_8d_jacobian(
            s_max, tf_max, f, psd_fg, mask, M, DL_REF, STD_ANGLES,
            dt_s, ts_s, n_sig, nfft, t_start, t_end,
            taper_left_M=taper_L, taper_right_M=taper_R,
            use_ell_max=8, generation=2, orbiting=orb, channels=chs,
        )
        J3 = compute_intrinsic_3d_jacobian(
            s_max, f, psd_fg, mask, M, DL_REF, STD_ANGLES,
            dt_s, ts_s, n_sig, nfft, t_start, t_end,
            taper_left_M=taper_L, taper_right_M=taper_R,
            use_ell_max=8, generation=2, orbiting=orb, channels=chs,
        )
        J11 = np.hstack([J8, J3])
        tf_cache = {l_max: tf_max}
        w_cache = {l_max: whiten_stack(tf_max, psd_fg, mask, df, chs)}
        for lv in levs[:-1]:
            _, tf_lv = eval_tdi_fft(
                loaded[lv], M, DL_REF, STD_ANGLES["iota"], STD_ANGLES["phi0"],
                STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                dt_s, ts_s, n_sig, nfft, t_start, t_end,
                taper_left_M=taper_L, taper_right_M=taper_R,
                use_ell_max=8, generation=2, orbiting=orb,
            )
            tf_cache[lv] = tf_lv
            w_cache[lv] = whiten_stack(tf_lv, psd_fg, mask, df, chs)
        mcache[M] = {
            "dt_s": dt_s, "ts_s": ts_s, "n_sig": n_sig, "nfft": nfft,
            "f": f, "df": df, "psd_fg": psd_fg, "psd_no": psd_no, "mask": mask,
            "snr_no": snr_no, "J8": J8, "J11": J11, "tf_cache": tf_cache, "w_cache": w_cache,
        }

    # Solve EVERY level pair across ALL 5 masses with exact 8D nonlinear optimization,
    # sweeping outward from M=1e6 Msun and checking rescaled neighboring-mass warm starts in both directions.
    sweep_order = [1.0e6, 3.0e5, 1.0e5, 3.0e6, 1.0e7]
    pair_mass_records: Dict[Tuple[float, str, str], Dict] = {}

    def rescale_x(x_src: np.ndarray, M_src: float, M_dst: float) -> np.ndarray:
        x_out = x_src.copy()
        x_out[1] = x_src[1] * (M_dst / M_src)
        return x_out

    for (la, lb) in pairs:
        nl_map: Dict[float, Dict] = {}
        pre_map: Dict[float, Dict] = {}
        for M in sweep_order:
            mc = mcache[M]
            f, psd_fg, psd_no, mask = mc["f"], mc["psd_fg"], mc["psd_no"], mc["mask"]
            tf_a, tf_b = mc["tf_cache"][la], mc["tf_cache"][lb]
            ha_w, hb_w = mc["w_cache"][la], mc["w_cache"][lb]
            nb2 = float(np.real(np.vdot(hb_w, hb_w)))
            mm_raw, delta_raw = lt.tdi_mismatch_raw(f, tf_b, tf_a, psd_fg, f_min=5e-5, f_max=0.1, channels=chs, generation=2)
            mm_tp, best_dt, best_dphi = lt.tdi_mismatch_aligned_t_phi(f, tf_b, tf_a, psd_fg, f_min=5e-5, f_max=0.1, channels=chs, generation=2)
            mm_raw_nofg, _ = lt.tdi_mismatch_raw(f, tf_b, tf_a, psd_no, f_min=5e-5, f_max=0.1, channels=chs, generation=2)
            mm_tp_nofg, _, _ = lt.tdi_mismatch_aligned_t_phi(f, tf_b, tf_a, psd_no, f_min=5e-5, f_max=0.1, channels=chs, generation=2)
            proj8_raw = project_cutler_vallisneri(mc["J8"], hb_w - ha_w, NAMES_8D)
            mm_extM_rawcv = proj8_raw["res_norm2"] / max(2.0 * nb2, 1e-300)
            pre_map[M] = {
                "nb2": nb2, "mm_raw": mm_raw, "delta_raw": delta_raw,
                "mm_tp": mm_tp, "best_dt": best_dt, "best_dphi": best_dphi,
                "mm_raw_nofg": mm_raw_nofg, "mm_tp_nofg": mm_tp_nofg,
                "proj8_raw": proj8_raw, "mm_extM_rawcv": mm_extM_rawcv,
            }
            extra_inits = [rescale_x(nl_map[m_prev]["best_x"], m_prev, M) for m_prev in nl_map]
            nl_map[M] = optimize_exact_8d_nonlinear(
                loaded[lb], loaded[la], hb_w, f, psd_fg, mask, M, DL_REF, STD_ANGLES,
                mc["dt_s"], mc["ts_s"], mc["n_sig"], mc["nfft"], t_start, t_end, proj8_raw["dtheta"],
                taper_left_M=taper_L, taper_right_M=taper_R,
                use_ell_max=8, generation=2, orbiting=orb, channels=chs, max_iters=12,
                J8_hi=mc["J8"], best_dt_fft=best_dt, best_dphi_fft=best_dphi,
                extra_inits=extra_inits,
            )

        # Cheap reverse neighbor check: propagate any better basin discovered at a neighboring mass
        for idx_m in [3, 2, 1, 0, 1, 2, 3, 4]:
            M = MASSES_DEFAULT[idx_m]
            mc = mcache[M]
            hb_w = mc["w_cache"][lb]
            cur_err2 = nl_map[M]["res_norm2_nl"]
            cur_x = nl_map[M]["best_x"]
            tu = lt.mass_time_sec(M)
            trigger_inits: List[np.ndarray] = []
            for nb_i in (idx_m - 1, idx_m + 1):
                if 0 <= nb_i < len(MASSES_DEFAULT):
                    M_nb = MASSES_DEFAULT[nb_i]
                    x_nb = rescale_x(nl_map[M_nb]["best_x"], M_nb, M)
                    # Only test if genuinely distinct from current solution
                    if (
                        abs(_wrap_pi(x_nb[2] - cur_x[2])) > 0.2
                        or abs(x_nb[0] - cur_x[0]) > 2e-4
                        or abs(x_nb[1] - cur_x[1]) > max(2.0, 1.0 * tu)
                    ):
                        e_nb, _, _, _ = eval_exact_8d_residual(
                            loaded[la], hb_w, mc["f"], mc["psd_fg"], mc["mask"], M, DL_REF,
                            mc["dt_s"], mc["ts_s"], mc["n_sig"], mc["nfft"], t_start, t_end, x_nb,
                            taper_left_M=taper_L, taper_right_M=taper_R, use_ell_max=8, generation=2, orbiting=orb, channels=chs,
                        )
                        if e_nb < 0.98 * cur_err2:
                            trigger_inits.append(x_nb)
            if trigger_inits:
                pr = pre_map[M]
                cand_nl = optimize_exact_8d_nonlinear(
                    loaded[lb], loaded[la], hb_w, mc["f"], mc["psd_fg"], mc["mask"], M, DL_REF, STD_ANGLES,
                    mc["dt_s"], mc["ts_s"], mc["n_sig"], mc["nfft"], t_start, t_end, {},
                    taper_left_M=taper_L, taper_right_M=taper_R,
                    use_ell_max=8, generation=2, orbiting=orb, channels=chs, max_iters=12,
                    J8_hi=mc["J8"], best_dt_fft=pr["best_dt"], best_dphi_fft=pr["best_dphi"],
                    extra_inits=trigger_inits,
                )
                if cand_nl["res_norm2_nl"] < cur_err2:
                    nl_map[M] = cand_nl

        for M in MASSES_DEFAULT:
            mc = mcache[M]
            pr = pre_map[M]
            nl_res = nl_map[M]
            nb2 = pr["nb2"]
            snr_b = math.sqrt(max(nb2, 1e-300))
            proj8 = project_cutler_vallisneri(mc["J8"], nl_res["res_w_nl"], NAMES_8D)
            proj11 = project_cutler_vallisneri(mc["J11"], nl_res["res_w_nl"], NAMES_11D)
            tot_bias_8 = {nm: abs(nl_res["best_dtheta"].get(nm, 0.0) + proj8["dtheta"][nm]) / max(proj8["sigma"][nm], 1e-300) for nm in NAMES_8D}
            tot_bias_11 = {nm: abs(nl_res["best_dtheta"].get(nm, 0.0) + proj11["dtheta"][nm]) / max(proj11["sigma"][nm], 1e-300) for nm in NAMES_11D}
            mm_extM_lin = nl_res["M_extM_nl"]
            mm_bf11_lin = proj11["res_norm2"] / max(2.0 * nb2, 1e-300)
            res_extM_norm2 = nl_res["res_norm2_nl"]
            res_bf11_norm2 = proj11["res_norm2"]
            max_b8 = max(tot_bias_8.values())
            max_b11 = max(tot_bias_11.values())

            pair_mass_records[(M, la, lb)] = {
                "sxs_id": sid,
                "category": info["category"],
                "lev_lo": la,
                "lev_hi": lb,
                "is_top_pair": (la == levs[-2] and lb == l_max),
                "is_consec": (int(lb.replace("Lev", "")) - int(la.replace("Lev", "")) == 1),
                "q": s_max["q"],
                "eta": s_max["eta"],
                "chi_eff": s_max["chi_eff"],
                "chi1p": s_max["chi1p"],
                "chi2p": s_max["chi2p"],
                "ecc": s_max["ecc"],
                "n_orbits": s_max["n_orbits"],
                "dur_M": dur_M,
                "M_det": M,
                "dt_sec": mc["dt_s"],
                "n_sig": mc["n_sig"],
                "nfft": mc["nfft"],
                "orbiting": orb,
                "snr_z1_fg": snr_b,
                "snr_z1_nofg": mc["snr_no"] if lb == l_max else None,
                "M_raw": float(pr["mm_raw"]),
                "delta_raw": float(pr["delta_raw"]),
                "M_tphi": float(pr["mm_tp"]),
                "M_raw_nofg": float(pr["mm_raw_nofg"]),
                "M_tphi_nofg": float(pr["mm_tp_nofg"]),
                "M_extM_rawcv": float(pr["mm_extM_rawcv"]),
                "M_extM_lin": float(mm_extM_lin),
                "M_extM_nl": float(nl_res["M_extM_nl"]),
                "M_bf11_lin": float(mm_bf11_lin),
                "rho_res_raw_z1": float(math.sqrt(max(0.0, 2.0 * nb2 * pr["mm_raw"]))),
                "rho_res_tphi_z1": float(math.sqrt(max(0.0, 2.0 * nb2 * pr["mm_tp"]))),
                "rho_res_extM_z1": float(math.sqrt(max(0.0, res_extM_norm2))),
                "rho_res_extM_nl_z1": float(math.sqrt(max(0.0, nl_res["res_norm2_nl"]))),
                "rho_res_bf11_z1": float(math.sqrt(max(0.0, res_bf11_norm2))),
                "rank_8d": proj8["rank"],
                "cond_8d": proj8["cond_norm"],
                "rank_11d": proj11["rank"],
                "cond_11d": proj11["cond_norm"],
                "best_dtheta_8d": nl_res["best_dtheta"],
                "biases_8d_z1": tot_bias_8,
                "max_bias_8d_z1": float(max_b8),
                "biases_11d_z1": tot_bias_11,
                "max_bias_11d_z1": float(max_b11),
                "max_bias_8d_per_snr": float(max_b8) / max(snr_b, 1e-30),
                "max_bias_11d_per_snr": float(max_b11) / max(snr_b, 1e-30),
            }

    sim_results = [pair_mass_records[(M, la, lb)] for M in MASSES_DEFAULT for (la, lb) in pairs]

    # Empirical multi-Lev convergence summary at M=1e6 Msun
    consec_1e6 = [r for r in sim_results if r["M_det"] == 1e6 and r["is_consec"]]
    consec_1e6.sort(key=lambda r: int(r["lev_lo"].replace("Lev", "")))
    ratios_raw, ratios_tp, ratios_ext, ratios_bf = [], [], [], []
    for i in range(len(consec_1e6) - 1):
        a, b = consec_1e6[i], consec_1e6[i + 1]
        if b["M_raw"] > 0:
            ratios_raw.append(math.sqrt(a["M_raw"] / b["M_raw"]))
        if b["M_tphi"] > 0:
            ratios_tp.append(math.sqrt(a["M_tphi"] / b["M_tphi"]))
        if b["M_extM_lin"] > 0:
            ratios_ext.append(math.sqrt(a["M_extM_lin"] / b["M_extM_lin"]))
        if b["M_bf11_lin"] > 0:
            ratios_bf.append(math.sqrt(a["M_bf11_lin"] / b["M_bf11_lin"]))
    mono_raw = all(consec_1e6[i]["M_raw"] >= consec_1e6[i + 1]["M_raw"] for i in range(len(consec_1e6) - 1)) if len(consec_1e6) >= 2 else None
    mono_tp = all(consec_1e6[i]["M_tphi"] >= consec_1e6[i + 1]["M_tphi"] for i in range(len(consec_1e6) - 1)) if len(consec_1e6) >= 2 else None
    mono_ext = all(consec_1e6[i]["M_extM_lin"] >= consec_1e6[i + 1]["M_extM_lin"] for i in range(len(consec_1e6) - 1)) if len(consec_1e6) >= 2 else None
    mono_bf = all(consec_1e6[i]["M_bf11_lin"] >= consec_1e6[i + 1]["M_bf11_lin"] for i in range(len(consec_1e6) - 1)) if len(consec_1e6) >= 2 else None
    sim_summary = {
        "sxs_id": sid, "category": info["category"], "levs": levs,
        "q": s_max["q"], "chi_eff": s_max["chi_eff"], "chi1p": s_max["chi1p"],
        "ecc": s_max["ecc"], "n_orbits": s_max["n_orbits"], "dur_M": dur_M,
        "consec_M_raw_1e6": [r["M_raw"] for r in consec_1e6],
        "consec_M_tphi_1e6": [r["M_tphi"] for r in consec_1e6],
        "consec_M_extM_1e6": [r["M_extM_lin"] for r in consec_1e6],
        "consec_M_bf11_1e6": [r["M_bf11_lin"] for r in consec_1e6],
        "conv_ratios_raw_amp": ratios_raw,
        "conv_ratios_tphi_amp": ratios_tp,
        "conv_ratios_extM_amp": ratios_ext,
        "conv_ratios_bf11_amp": ratios_bf,
        "monotonic_raw": mono_raw,
        "monotonic_tphi": mono_tp,
        "monotonic_extM": mono_ext,
        "monotonic_bf11": mono_bf,
    }
    top1e6 = consec_1e6[-1] if consec_1e6 else {}
    print(f"  [{sid}] done in {time.time()-t_wall0:.1f}s | M=1e6 top ({top1e6.get('lev_lo')},{top1e6.get('lev_hi')}): "
          f"SNR={top1e6.get('snr_z1_fg',0):.0f} M_raw={top1e6.get('M_raw',0):.2e} M_tp={top1e6.get('M_tphi',0):.2e} "
          f"M_ext_nl={top1e6.get('M_extM_nl',0):.2e} M_bf11={top1e6.get('M_bf11_lin',0):.2e} "
          f"mono_tp={mono_tp} mono_ext={mono_ext} r_bf11={[round(x,2) for x in ratios_bf]}", flush=True)
    del loaded, mcache; gc.collect()
    return sim_results, sim_summary


def run_stage_b(workers: int = 1, fresh: bool = False):
    print(f"\n=== STAGE B: 18-sim Multi-Resolution SXS v3 Survey (workers={workers}, fresh={fresh}) ===", flush=True)
    man = json.loads(MANIFEST_PATH.read_text())
    res_path = OUT_DIR / "multires_survey.json"
    sum_path = OUT_DIR / "multires_convergence.json"
    if fresh:
        by_sid_res: Dict[str, List[Dict]] = {}
        by_sid_sum: Dict[str, Dict] = {}
    else:
        old_res = json.loads(res_path.read_text()) if res_path.exists() else []
        old_sum = json.loads(sum_path.read_text()) if sum_path.exists() else []
        by_sid_sum = {c["sxs_id"]: c for c in old_sum}
        by_sid_res = {}
        for r in old_res:
            by_sid_res.setdefault(r["sxs_id"], []).append(r)

    todo = [(sid, info) for sid, info in man.items() if sid not in by_sid_sum]
    # Schedule longest simulations first when running in parallel so wall time is minimized
    if workers > 1:
        def _weight(item):
            levs = item[1]["levs"]
            return max(v.get("n_times", 0) for v in levs.values()) * len(levs)
        todo.sort(key=_weight, reverse=True)

    def _flush():
        ordered_res = []
        ordered_sum = []
        for sid in man:
            if sid in by_sid_sum:
                ordered_res.extend(by_sid_res[sid])
                ordered_sum.append(by_sid_sum[sid])
        res_path.write_text(json.dumps(ordered_res, indent=2))
        sum_path.write_text(json.dumps(ordered_sum, indent=2))

    if workers <= 1:
        for sid, info in todo:
            s_res, s_sum = _run_stage_b_sim(sid, info)
            by_sid_res[sid] = s_res
            by_sid_sum[sid] = s_sum
            _flush()
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            fut_map = {ex.submit(_run_stage_b_sim, sid, info): sid for sid, info in todo}
            for fut in as_completed(fut_map):
                sid = fut_map[fut]
                s_res, s_sum = fut.result()
                by_sid_res[sid] = s_res
                by_sid_sum[sid] = s_sum
                _flush()


# ---------------------------------------------------------------------------
# Stage C: Inclination & Higher-Harmonic Ablation
# ---------------------------------------------------------------------------
def run_stage_c():
    print("\n=== STAGE C: Inclination & Higher-Harmonic Ablation ===", flush=True)
    man = json.loads(MANIFEST_PATH.read_text())
    targets = ["SXS:BBH:1154", "SXS:BBH:1220", "SXS:BBH:1107", "SXS:BBH:1215", "SXS:BBH:0165", "SXS:BBH:1360", "SXS:BBH:1110"]
    iotas = [0.0, math.pi / 6.0, math.pi / 3.0, math.pi / 2.0]
    lmaxs = [2, 3, 4, 5, 6, 8]
    rows = []

    for sid in targets:
        levs = sorted(man[sid]["levs"].keys(), key=lambda s: int(s.replace("Lev", "")))
        la, lb = levs[-2], levs[-1]
        s_lo = load_sim_lev(sid, la)
        s_hi = load_sim_lev(sid, lb)
        t_start = max(s_lo["t_rel"], s_hi["t_rel"])
        t_end = min(s_lo["t_end_rec"], s_hi["t_end_rec"])
        dur_M = t_end - t_start
        taper_L = min(300.0, 0.08 * dur_M)
        taper_R = min(30.0, 0.02 * dur_M)
        for M in (1.0e6, 1.0e7):
            dt_M_t = 0.5 if dur_M / 0.5 <= 200000 else dur_M / 200000.0
            dt_s, ts_s, n_sig, nfft = choose_grid_params(M, t_start, t_end, dt_M_target=dt_M_t, dt_cap_sec=5.0, pad_factor=2)
            if nfft > (1 << 20):
                dt_s = max(dt_s, dur_M * lt.mass_time_sec(M) / 300000.0)
                dt_s, ts_s, n_sig, nfft = choose_grid_params(M, t_start, t_end, dt_M_target=dt_s / lt.mass_time_sec(M), dt_cap_sec=dt_s, pad_factor=1)
            for io in iotas:
                # Reference full ell_max=8 high-res for HM omission mismatch
                f, tf_hi_8 = eval_tdi_fft(
                    s_hi, M, DL_REF, io, STD_ANGLES["phi0"],
                    STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                    dt_s, ts_s, n_sig, nfft, t_start, t_end,
                    taper_left_M=taper_L, taper_right_M=taper_R, use_ell_max=8, generation=2,
                )
                psd = lt.lisa_tdi_psd(f, generation=2, include_foreground=True, T_obs_yr=4.0)
                snr_8 = lt.tdi_snr(f, tf_hi_8, psd, f_min=5e-5, f_max=0.1, channels=("A", "E", "T"), generation=2)
                for lm in lmaxs:
                    _, tf_hi_lm = eval_tdi_fft(
                        s_hi, M, DL_REF, io, STD_ANGLES["phi0"],
                        STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                        dt_s, ts_s, n_sig, nfft, t_start, t_end,
                        taper_left_M=taper_L, taper_right_M=taper_R, use_ell_max=lm, generation=2,
                    ) if lm < 8 else (f, tf_hi_8)
                    _, tf_lo_lm = eval_tdi_fft(
                        s_lo, M, DL_REF, io, STD_ANGLES["phi0"],
                        STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                        dt_s, ts_s, n_sig, nfft, t_start, t_end,
                        taper_left_M=taper_L, taper_right_M=taper_R, use_ell_max=lm, generation=2,
                    )
                    mm_nr_raw, _ = lt.tdi_mismatch_raw(f, tf_hi_lm, tf_lo_lm, psd, f_min=5e-5, f_max=0.1, channels=("A", "E", "T"), generation=2)
                    mm_nr_tp, _, _ = lt.tdi_mismatch_aligned_t_phi(f, tf_hi_lm, tf_lo_lm, psd, f_min=5e-5, f_max=0.1, channels=("A", "E", "T"), generation=2)
                    mm_hm_omit = 0.0
                    if lm < 8:
                        mm_hm_omit, _, _ = lt.tdi_mismatch_aligned_t_phi(f, tf_hi_8, tf_hi_lm, psd, f_min=5e-5, f_max=0.1, channels=("A", "E", "T"), generation=2)
                    rows.append({
                        "sxs_id": sid, "lev_lo": la, "lev_hi": lb, "q": s_hi["q"],
                        "M_det": M, "iota_rad": io, "iota_deg": round(math.degrees(io), 1),
                        "ell_max": lm, "snr_z1": snr_8,
                        "M_nr_raw": float(mm_nr_raw), "M_nr_tphi": float(mm_nr_tp),
                        "M_hm_omit_tphi": float(mm_hm_omit),
                    })
        print(f"  ablation done for {sid}", flush=True)
        del s_lo, s_hi; gc.collect()
    (OUT_DIR / "inclination_hm_ablation.json").write_text(json.dumps(rows, indent=2))


# ---------------------------------------------------------------------------
# Stage D: Waveform Length Scaling on Long Multi-Lev Simulations
# ---------------------------------------------------------------------------
def run_stage_d():
    print("\n=== STAGE D: Waveform Length Scaling (N_orbits truncation) ===", flush=True)
    man = json.loads(MANIFEST_PATH.read_text())
    long_targets = [
        ("SXS:BBH:1110", [10, 20, 35, 60, 100, 140, 170]),
        ("SXS:BBH:1415", [10, 20, 35, 60, 100, 140]),
        ("SXS:BBH:2265", [10, 20, 35, 50, 62]),
    ]
    rows = []
    fits = []

    for sid, orb_list in long_targets:
        levs = sorted(man[sid]["levs"].keys(), key=lambda s: int(s.replace("Lev", "")))
        la, lb = levs[-2], levs[-1]
        s_lo = load_sim_lev(sid, la)
        s_hi = load_sim_lev(sid, lb)
        t_rel = max(s_lo["t_rel"], s_hi["t_rel"])
        t_end = min(s_lo["t_end_rec"], s_hi["t_end_rec"])
        # Map target N_orbits before merger -> t_start_M using unwrapped h22 phase of s_hi
        h22 = s_hi["modes"][:, sr.mode_index(2, 2, s_hi["ell_min"])]
        mp = (s_hi["t"] >= t_rel) & (s_hi["t"] <= 0.0)
        t_p = s_hi["t"][mp]
        ph = np.unwrap(np.angle(h22[mp]))
        orbs_rem = np.abs(ph[-1] - ph) / (4.0 * math.pi)
        max_orbs = float(orbs_rem[0])

        prev_x_by_m: Dict[Tuple[float, int], np.ndarray] = {}
        rows_sim: Dict[Tuple[float, int], Dict] = {}
        for M in (1.0e6, 3.0e5):
            prev_x_orb: np.ndarray | None = None
            for n_orb_req in orb_list:
                if n_orb_req > max_orbs - 0.5:
                    continue
                idx = int(np.argmin(np.abs(orbs_rem - n_orb_req)))
                t_start = float(t_p[idx])
                dur_M = t_end - t_start
                taper_L = min(300.0, 0.06 * dur_M)
                dt_M_t = 0.5 if dur_M / 0.5 <= 220000 else dur_M / 220000.0
                dt_s, ts_s, n_sig, nfft = choose_grid_params(M, t_start, t_end, dt_M_target=dt_M_t, dt_cap_sec=5.0, pad_factor=2)
                if nfft > (1 << 20):
                    dt_s = max(dt_s, dur_M * lt.mass_time_sec(M) / 350000.0)
                    dt_s, ts_s, n_sig, nfft = choose_grid_params(M, t_start, t_end, dt_M_target=dt_s / lt.mass_time_sec(M), dt_cap_sec=dt_s, pad_factor=1)
                orb_flag = False
                f, tf_hi = eval_tdi_fft(
                    s_hi, M, DL_REF, STD_ANGLES["iota"], STD_ANGLES["phi0"],
                    STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                    dt_s, ts_s, n_sig, nfft, t_start, t_end,
                    taper_left_M=taper_L, taper_right_M=30.0, use_ell_max=8, generation=2, orbiting=orb_flag,
                )
                _, tf_lo = eval_tdi_fft(
                    s_lo, M, DL_REF, STD_ANGLES["iota"], STD_ANGLES["phi0"],
                    STD_ANGLES["lam"], STD_ANGLES["beta"], STD_ANGLES["psi"],
                    dt_s, ts_s, n_sig, nfft, t_start, t_end,
                    taper_left_M=taper_L, taper_right_M=30.0, use_ell_max=8, generation=2, orbiting=orb_flag,
                )
                df = f[1] - f[0]
                psd = lt.lisa_tdi_psd(f, generation=2, include_foreground=True, T_obs_yr=4.0)
                mask = build_mask(f, f_min=5e-5, f_max=0.1, generation=2, null_guard=1e-2)
                chs = ("A", "E", "T")
                h_hi_w = whiten_stack(tf_hi, psd, mask, df, chs)
                nh2 = float(np.real(np.vdot(h_hi_w, h_hi_w)))
                mm_raw, delta = lt.tdi_mismatch_raw(f, tf_hi, tf_lo, psd, f_min=5e-5, f_max=0.1, channels=chs, generation=2)
                mm_tp, bdt, bdp = lt.tdi_mismatch_aligned_t_phi(f, tf_hi, tf_lo, psd, f_min=5e-5, f_max=0.1, channels=chs, generation=2)
                p_flat = {ch: np.ones_like(f) for ch in chs}
                mm_flat_raw, _ = lt.tdi_mismatch_raw(f, tf_hi, tf_lo, p_flat, f_min=5e-5, f_max=0.1, channels=("A", "E"), generation=2)
                J8 = compute_exact_8d_jacobian(
                    s_hi, tf_hi, f, psd, mask, M, DL_REF, STD_ANGLES,
                    dt_s, ts_s, n_sig, nfft, t_start, t_end,
                    taper_left_M=taper_L, taper_right_M=30.0, use_ell_max=8, generation=2, orbiting=orb_flag, channels=chs,
                )
                J3 = compute_intrinsic_3d_jacobian(
                    s_hi, f, psd, mask, M, DL_REF, STD_ANGLES,
                    dt_s, ts_s, n_sig, nfft, t_start, t_end,
                    taper_left_M=taper_L, taper_right_M=30.0, use_ell_max=8, generation=2, orbiting=orb_flag, channels=chs,
                )
                ex_inits: List[np.ndarray] = []
                if prev_x_orb is not None:
                    ex_inits.append(prev_x_orb.copy())
                if (1.0e6, n_orb_req) in prev_x_by_m and M != 1.0e6:
                    x_nb = prev_x_by_m[(1.0e6, n_orb_req)].copy()
                    x_nb[1] *= (M / 1.0e6)
                    ex_inits.append(x_nb)
                nl_d = optimize_exact_8d_nonlinear(
                    s_hi, s_lo, h_hi_w, f, psd, mask, M, DL_REF, STD_ANGLES,
                    dt_s, ts_s, n_sig, nfft, t_start, t_end, {},
                    taper_left_M=taper_L, taper_right_M=30.0, use_ell_max=8, generation=2, orbiting=orb_flag,
                    channels=chs, max_iters=12, J8_hi=J8, best_dt_fft=bdt, best_dphi_fft=bdp,
                    extra_inits=ex_inits,
                )
                prev_x_orb = nl_d["best_x"].copy()
                prev_x_by_m[(M, n_orb_req)] = nl_d["best_x"].copy()
                proj11 = project_cutler_vallisneri(np.hstack([J8, J3]), nl_d["res_w_nl"], NAMES_11D)
                rows_sim[(M, n_orb_req)] = {
                    "sxs_id": sid, "lev_lo": la, "lev_hi": lb, "M_det": M,
                    "n_orbits_trunc": float(orbs_rem[idx]), "dur_M": dur_M,
                    "orbiting": orb_flag, "snr_z1": math.sqrt(max(0.0, nh2)),
                    "M_raw": float(mm_raw), "M_flat_raw": float(mm_flat_raw),
                    "M_tphi": float(mm_tp),
                    "M_extM_lin": float(nl_d["M_extM_nl"]),
                    "M_bf11_lin": float(proj11["res_norm2"] / max(2.0 * nh2, 1e-300)),
                }
        for M in (3.0e5, 1.0e6):
            sub = [rows_sim[(M, n)] for n in orb_list if (M, n) in rows_sim]
            rows.extend(sub)
            if len(sub) >= 3:
                logN = np.log([r["n_orbits_trunc"] for r in sub])
                fit_row = {"sxs_id": sid, "M_det": M, "n_pts": len(sub)}
                for key in ("M_raw", "M_flat_raw", "M_tphi", "M_extM_lin", "M_bf11_lin"):
                    vals = np.array([r[key] for r in sub])
                    if np.all(vals > 0):
                        logM = np.log(vals)
                        slope, intercept = np.polyfit(logN, logM, 1)
                        resid = logM - (slope * logN + intercept)
                        sxx = float(np.sum((logN - logN.mean()) ** 2))
                        se = math.sqrt(float(np.sum(resid ** 2)) / max(len(sub) - 2, 1) / max(sxx, 1e-30))
                        fit_row[f"beta_{key}"] = float(slope)
                        fit_row[f"se_{key}"] = float(se)
                        n0 = sub[-1]["n_orbits_trunc"]
                        fit_row[f"amp_factor_1e3_{key}"] = float((1e3 / n0) ** (0.5 * max(0.0, slope)))
                        fit_row[f"amp_factor_1e4_{key}"] = float((1e4 / n0) ** (0.5 * max(0.0, slope)))
                        fit_row[f"amp_factor_1e5_{key}"] = float((1e5 / n0) ** (0.5 * max(0.0, slope)))
                fits.append(fit_row)
                print(f"  {sid} M={M:.0e}: beta_raw={fit_row.get('beta_M_raw',0):.2f}±{fit_row.get('se_M_raw',0):.2f}, "
                      f"beta_flat={fit_row.get('beta_M_flat_raw',0):.2f}, beta_tp={fit_row.get('beta_M_tphi',0):.2f}, "
                      f"beta_ext={fit_row.get('beta_M_extM_lin',0):.2f}, beta_bf11={fit_row.get('beta_M_bf11_lin',0):.2f}", flush=True)
        del s_lo, s_hi; gc.collect()
    (OUT_DIR / "length_scaling.json").write_text(json.dumps({"rows": rows, "fits": fits}, indent=2))


# ---------------------------------------------------------------------------
# Stage E: Isotropic Sky / Orientation Monte Carlo (24 draws x 6 sims)
# ---------------------------------------------------------------------------
def run_stage_e():
    print("\n=== STAGE E: Isotropic Sky/Orientation Monte Carlo ===", flush=True)
    man = json.loads(MANIFEST_PATH.read_text())
    targets = ["SXS:BBH:1154", "SXS:BBH:1107", "SXS:BBH:0172", "SXS:BBH:1215", "SXS:BBH:0165", "SXS:BBH:1360"]
    rng = np.random.default_rng(20261225)
    n_draws = 24
    draws = [
        {
            "iota": float(np.arccos(rng.uniform(-1.0, 1.0))),
            "phi0": float(rng.uniform(0.0, 2.0 * math.pi)),
            "lam": float(rng.uniform(0.0, 2.0 * math.pi)),
            "beta": float(np.arcsin(rng.uniform(-1.0, 1.0))),
            "psi": float(rng.uniform(0.0, math.pi)),
        }
        for _ in range(n_draws)
    ]
    M = 1.0e6
    out = []
    for sid in targets:
        levs = sorted(man[sid]["levs"].keys(), key=lambda s: int(s.replace("Lev", "")))
        la, lb = levs[-2], levs[-1]
        s_lo = load_sim_lev(sid, la)
        s_hi = load_sim_lev(sid, lb)
        t_start = max(s_lo["t_rel"], s_hi["t_rel"])
        t_end = min(s_lo["t_end_rec"], s_hi["t_end_rec"])
        dur_M = t_end - t_start
        taper_L = min(300.0, 0.08 * dur_M)
        dt_s, ts_s, n_sig, nfft = choose_grid_params(M, t_start, t_end, dt_M_target=0.5, dt_cap_sec=5.0, pad_factor=2)
        sample_rows = []
        for ang in draws:
            f, tf_hi = eval_tdi_fft(
                s_hi, M, DL_REF, ang["iota"], ang["phi0"], ang["lam"], ang["beta"], ang["psi"],
                dt_s, ts_s, n_sig, nfft, t_start, t_end, taper_left_M=taper_L, taper_right_M=30.0, generation=2,
            )
            _, tf_lo = eval_tdi_fft(
                s_lo, M, DL_REF, ang["iota"], ang["phi0"], ang["lam"], ang["beta"], ang["psi"],
                dt_s, ts_s, n_sig, nfft, t_start, t_end, taper_left_M=taper_L, taper_right_M=30.0, generation=2,
            )
            psd = lt.lisa_tdi_psd(f, generation=2, include_foreground=True, T_obs_yr=4.0)
            snr = lt.tdi_snr(f, tf_hi, psd, f_min=5e-5, f_max=0.1, channels=("A", "E", "T"), generation=2)
            mm_raw, _ = lt.tdi_mismatch_raw(f, tf_hi, tf_lo, psd, f_min=5e-5, f_max=0.1, channels=("A", "E", "T"), generation=2)
            mm_tp, _, _ = lt.tdi_mismatch_aligned_t_phi(f, tf_hi, tf_lo, psd, f_min=5e-5, f_max=0.1, channels=("A", "E", "T"), generation=2)
            sample_rows.append({"snr_z1": snr, "M_raw": float(mm_raw), "M_tphi": float(mm_tp), "iota": ang["iota"]})
        def stats(key):
            arr = np.array([r[key] for r in sample_rows])
            return {"p10": float(np.percentile(arr, 10)), "median": float(np.median(arr)),
                    "p90": float(np.percentile(arr, 90)), "max": float(np.max(arr)), "min": float(np.min(arr))}
        summary = {"sxs_id": sid, "lev_lo": la, "lev_hi": lb, "M_det": M, "n_draws": n_draws,
                   "snr_z1": stats("snr_z1"), "M_raw": stats("M_raw"), "M_tphi": stats("M_tphi")}
        out.append(summary)
        print(f"  {sid}: M_tphi median={summary['M_tphi']['median']:.2e} [p10={summary['M_tphi']['p10']:.2e}, p90={summary['M_tphi']['p90']:.2e}, max={summary['M_tphi']['max']:.2e}]", flush=True)
        del s_lo, s_hi; gc.collect()
    (OUT_DIR / "orientation_mc.json").write_text(json.dumps(out, indent=2))


# ---------------------------------------------------------------------------
# Stage F: Derived Improvement Factors & FD Grid Requirements Summary
# ---------------------------------------------------------------------------
def run_stage_f():
    print("\n=== STAGE F: Summary Tables (Improvement Factors & FD Grid) ===", flush=True)
    survey = json.loads((OUT_DIR / "multires_survey.json").read_text())
    conv = json.loads((OUT_DIR / "multires_convergence.json").read_text())
    conv_map = {c["sxs_id"]: c for c in conv}

    # For each top pair (Lev_{max-1}, Lev_max) across all 18 sims & M in [1e5, 1e6, 1e7]:
    # Compute required amplitude-error improvement factor F_h = rho * sqrt(2 * M) for rho=1e3, 1e4
    # (and mismatch factor F_M = F_h^2), plus SpEC 2610.24283 (100x in Delta => 10x in amplitude) residual factor,
    # plus FD grid spacing N_FD = N_0 * F_h^(1/p) for p=4,6,8 anchored to Ferguson+21 (N_0=200 at q=1, 280 at q>=4).
    summary_rows = []
    for r in survey:
        if not r["is_top_pair"]:
            continue
        sid = r["sxs_id"]
        c = conv_map.get(sid, {})
        # Conservative empirical convergence ratio per Lev (use min ratio if monotonic, else report None!)
        r_tp = c.get("conv_ratios_tphi_amp", [])
        eff_r = min(r_tp) if (c.get("monotonic_tphi") and r_tp and min(r_tp) > 1.05) else None
        for rho in (1000.0, 10000.0):
            F_raw = rho * math.sqrt(max(0.0, 2.0 * r["M_raw"]))
            F_tp = rho * math.sqrt(max(0.0, 2.0 * r["M_tphi"]))
            F_ext = rho * math.sqrt(max(0.0, 2.0 * r["M_extM_lin"]))
            F_bf11 = rho * math.sqrt(max(0.0, 2.0 * r["M_bf11_lin"]))
            F_bias8 = rho * r["max_bias_8d_per_snr"]
            F_bias11 = rho * r["max_bias_11d_per_snr"]
            # Estimated additional SXS Levs needed beyond Lev_max if empirical ratio persists (strictly illustrative!)
            extra_levs = math.log(max(F_bf11, 1.0)) / math.log(eff_r) if (eff_r and F_bf11 > 1.0) else (0.0 if F_bf11 <= 1.0 else None)
            # SpEC Oct 2026 (2610.24283) achieved ~100x reduction in Delta => 10x in amplitude h
            F_bf11_after_spec26 = F_bf11 / 10.0
            summary_rows.append({
                "sxs_id": sid, "category": r["category"],
                "lev_lo": r["lev_lo"], "lev_hi": r["lev_hi"],
                "q": r["q"], "chi_eff": r["chi_eff"], "chi1p": r["chi1p"],
                "ecc": r["ecc"], "n_orbits": r["n_orbits"],
                "M_det": r["M_det"], "rho": rho, "snr_z1_fg": r["snr_z1_fg"],
                "F_h_raw": F_raw, "F_h_tphi": F_tp, "F_h_extM": F_ext, "F_h_bf11": F_bf11,
                "F_bias_8d": F_bias8, "F_bias_11d": F_bias11,
                "F_h_bf11_after_spec26_10x": F_bf11_after_spec26,
                "extra_sxs_levs_if_monotonic": extra_levs,
                "fd4_mult": F_bf11 ** 0.25 if F_bf11 > 1.0 else 1.0,
                "fd6_mult": F_bf11 ** (1.0 / 6.0) if F_bf11 > 1.0 else 1.0,
                "fd8_mult": F_bf11 ** 0.125 if F_bf11 > 1.0 else 1.0,
                "eff_conv_r_amp": eff_r,
            })
    (OUT_DIR / "improvement_summary.json").write_text(json.dumps(summary_rows, indent=2))
    print(f"Wrote {len(summary_rows)} summary rows to {OUT_DIR / 'improvement_summary.json'}", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", default="all", help="Comma-separated stages from A,B,C,D,E,F or 'all'")
    parser.add_argument("--workers", type=int, default=1, help="Parallel worker processes for Stage B (default 1)")
    parser.add_argument("--fresh", action="store_true", help="Recompute Stage B from scratch instead of resuming")
    args = parser.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    stages = ["A", "B", "C", "D", "E", "F"] if args.stage == "all" else [s.strip().upper() for s in args.stage.split(",")]
    t0 = time.time()
    for st in stages:
        if st == "B":
            run_stage_b(workers=args.workers, fresh=args.fresh)
        else:
            {"A": run_stage_a, "C": run_stage_c, "D": run_stage_d, "E": run_stage_e, "F": run_stage_f}[st]()
    print(f"\nALL REQUESTED STAGES ({','.join(stages)}) COMPLETE in {time.time()-t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
