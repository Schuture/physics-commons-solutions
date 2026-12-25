#!/usr/bin/env python3
"""
PC-012442: Chiral scalar-to-baryon mass hierarchy below the conformal window.

Self-contained analysis script:
  1. Verifies exact analytical identities in LO dEFT with baryon coupling,
     corrected R_{S,N_f} relation, V_Delta master formula, and SU(N_f)
     singlet pi-pi amplitude.
  2. Reproduces published dEFT fits of arXiv:2512.16863 (Table I),
     arXiv:2305.03665 (Table I), arXiv:2401.00267 (Table I),
     arXiv:2312.13761 (R_{S,8}), and arXiv:2505.08658 (Table II).
  3. Runs potential-independent diagnostics (R_{S,8}(m), log slopes eta,
     monotonicity of M_d^2/F_pi^2) on LSD (Nf=8, Nf=4) and LatKMI (Nf=8).
  4. Runs joint dEFT + baryon fits (V_Delta unconstrained, V_4, fixed-Delta
     profile likelihood, 3-term V_3, constrained m_D=0 CFT, baryon NLO terms)
     with mass-range convergence tables and parametric bootstrap (with
     sample-size convergence table).
  5. Computes chiral-limit (M_pi=0) D -> pi pi widths and unitarized
     second-Riemann-sheet 0++ pole positions (K-matrix and 1-loop bubble
     resummation across renormalization scales mu) for Nf=2,4,8 and
     hypothetical Nf=9,10.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-012442 python3 submission/PC-012442/analyze_dilaton_baryon.py
"""
import json
import math
import os
import numpy as np
from scipy import optimize, special

np.set_printoptions(precision=5, suppress=True)

# ---------------------------------------------------------------------------
# 1. Published lattice datasets (transcribed verbatim from arXiv e-prints)
# ---------------------------------------------------------------------------

# LSD SU(3) Nf=8, beta_F=4.8, beta_A=-beta_F/4, nHYP staggered fermions
# Table tab:data_stat+sys of arXiv:2306.06095 (reproduced in Tab. 3 of arXiv:2512.16863)
# Note: F_pi is in the ~92 MeV QCD normalization (M_rho/F_pi ~ 8).
# F_S satisfies <0| m sum_i psi_bar_i psi_i |sigma> = F_S M_d^2.
LSD23 = {
    "Nf": 8,
    "mq": np.array([0.00125, 0.00222, 0.00500, 0.00750, 0.00889]),
    "Mpi": np.array([0.0811, 0.1087, 0.1657, 0.2057, 0.2253]),
    "eMpi": np.array([0.0013, 0.0018, 0.0027, 0.0034, 0.0037]),
    "Fpi": np.array([0.02168, 0.02794, 0.03982, 0.04831, 0.05262]),
    "eFpi": np.array([0.00036, 0.00047, 0.00066, 0.00080, 0.00088]),
    "Md": np.array([0.1174, 0.1545, 0.2408, 0.2744, 0.301]),
    "eMd": np.array([0.0048, 0.0083, 0.0087, 0.0085, 0.012]),
    "FS": np.array([0.0254, 0.0361, 0.0536, 0.0711, 0.0787]),
    "eFS": np.array([0.0017, 0.0037, 0.0033, 0.0038, 0.0060]),
    # M_pi / (k cot delta) on largest volume from arXiv:2106.13534 Table tab:data
    # (64^3, 48^3, 48^3, 48^3, 32^3)
    "Mpi_a0": np.array([-0.309, -0.333, -0.340, -0.3887, -0.376]),
    "eMpi_a0": np.array([0.012, 0.017, 0.018, 0.0041, 0.019]),
    # arXiv:1807.08411 Table tab:sim_pars and tab:spec_results (same beta_F=4.8 action & mq)
    "s8t0": np.array([4.7345, 4.5742, 4.1371, 3.7820, 3.6152]),
    "es8t0": np.array([0.0014, 0.0021, 0.0033, 0.0019, 0.0032]),
    "MN_s8t0": np.array([1.08, 1.43, 1.813, 1.85, 2.101]),
    "eMN_s8t0": np.array([0.14, 0.11, 0.029, 0.28, 0.024]),
    "Mrho_s8t0": np.array([0.809, 1.005, 1.251, 1.3979, 1.4797]),
    "eMrho_s8t0": np.array([0.031, 0.017, 0.026, 0.0029, 0.0076]),
    # Same-ensemble F_pi, M_pi, M_sigma from arXiv:1807.08411 for ratio cross-checks
    "Mpi18_s8t0": np.array([0.3885, 0.5036, 0.6988, 0.7798, 0.824]),
    "Fpi18_s8t0": np.array([0.10052, 0.12524, 0.1639, 0.18150, 0.1918]),
    "Msig18_s8t0": np.array([0.42, 0.599, 0.753, 0.973, 1.01]),
    "eMsig18_s8t0": np.array([0.15, 0.091, 0.099, 0.025, 0.11]),
}
LSD23["MN"] = LSD23["MN_s8t0"] / LSD23["s8t0"]
LSD23["eMN"] = LSD23["MN"] * np.hypot(
    LSD23["eMN_s8t0"] / LSD23["MN_s8t0"], LSD23["es8t0"] / LSD23["s8t0"]
)
LSD23["Mrho"] = LSD23["Mrho_s8t0"] / LSD23["s8t0"]
LSD23["eMrho"] = LSD23["Mrho"] * np.hypot(
    LSD23["eMrho_s8t0"] / LSD23["Mrho_s8t0"], LSD23["es8t0"] / LSD23["s8t0"]
)
LSD23["Msig18"] = LSD23["Msig18_s8t0"] / LSD23["s8t0"]
LSD23["eMsig18"] = LSD23["eMsig18_s8t0"] / LSD23["s8t0"]

# Largest-volume M_N from arXiv:1807.08411 Table tab:spec_results_FV
# (0.005: 48^3x96, 0.0075: 48^3x96, 0.00889: 32^3x64)
LSD23_FV = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in LSD23.items()}
LSD23_FV["MN_s8t0"] = np.array([1.08, 1.43, 1.814, 1.966, 2.060])
LSD23_FV["eMN_s8t0"] = np.array([0.14, 0.11, 0.025, 0.012, 0.012])
LSD23_FV["MN"] = LSD23_FV["MN_s8t0"] / LSD23_FV["s8t0"]
LSD23_FV["eMN"] = LSD23_FV["MN"] * np.hypot(
    LSD23_FV["eMN_s8t0"] / LSD23_FV["MN_s8t0"], LSD23_FV["es8t0"] / LSD23_FV["s8t0"]
)

# LatKMI SU(3) Nf=8, beta=3.8, HISQ fermions (largest volume at each mf)
# mf=0.009 (48^3x64) from arXiv:2505.08658 Tables tab:spect48 & t0.tex
# mf=0.012..0.06 from arXiv:1610.07011 Tables had_spectI/II, tab:simulations, tab:t0w0
# Note: LatKMI F_pi is in the ~131 MeV convention, so F_pi_LSD = F_pi_KMI / sqrt(2).
KMI_F_RAW = np.array([0.03971, 0.04542, 0.05054, 0.05848, 0.07157, 0.08264, 0.10134])
KMI_eF_RAW = np.array([0.00020, 0.00027, 0.00015, 0.00015, 0.00010, 0.00010, 0.00016])
KMI_MD_SYS_UP = np.array([0.0, 0.0, 0.0, 0.039, 0.024, 0.017, 0.12])
KMI_MD_SYS_DN = np.array([0.033, 0.025, 0.073, 0.0, 0.0, 0.0, 0.0])
KMI_MD_STAT = np.array([0.017, 0.015, 0.023, 0.017, 0.027, 0.043, 0.07])
KMI_t0 = np.array([5.0762, 4.7543, 4.4556, 4.0304, 3.3842, 2.9563, 2.3932])
KMI_et0 = np.array([0.0072, 0.0055, 0.0066, 0.0050, 0.0033, 0.0039, 0.0007])

LATKMI = {
    "Nf": 8,
    "mq": np.array([0.009, 0.012, 0.015, 0.02, 0.03, 0.04, 0.06]),
    "Mpi": np.array([0.13950, 0.16362, 0.18614, 0.22052, 0.28122, 0.33501, 0.43001]),
    "eMpi": np.array([0.00056, 0.00043, 0.00044, 0.00033, 0.00024, 0.00021, 0.00029]),
    "Fpi_raw": KMI_F_RAW,
    "Fpi": KMI_F_RAW / math.sqrt(2.0),
    "eFpi": KMI_eF_RAW / math.sqrt(2.0),
    "Md": np.array([0.112, 0.151, 0.162, 0.190, 0.282, 0.365, 0.46]),
    "eMd_stat": KMI_MD_STAT,
    "eMd_sys_up": KMI_MD_SYS_UP,
    "eMd_sys_dn": KMI_MD_SYS_DN,
    # Symmetrized conservative total error: sqrt(stat^2 + max(sys_up, sys_dn)^2)
    "eMd_tot": np.sqrt(KMI_MD_STAT**2 + np.maximum(KMI_MD_SYS_UP, KMI_MD_SYS_DN)**2),
    # Average-squared systematic error (closer to half-range): sqrt(stat^2 + (0.5*(up+dn))^2)
    "eMd_half": np.sqrt(KMI_MD_STAT**2 + (0.5 * (KMI_MD_SYS_UP + KMI_MD_SYS_DN))**2),
    "MN": np.array([0.3202, 0.3697, 0.4200, 0.4773, 0.6042, 0.6939, 0.8781]),
    "eMN": np.array([0.0022, 0.0024, 0.0062, 0.0037, 0.0023, 0.0026, 0.0069]),
    "Mrho": np.array([0.2225, 0.2536, 0.2827, 0.3223, 0.4075, 0.4719, 0.5839]),
    "eMrho": np.array([0.0024, 0.0017, 0.0021, 0.0031, 0.0024, 0.0023, 0.0023]),
    "s8t0": np.sqrt(8.0 * KMI_t0),
    "es8t0": np.sqrt(8.0 * KMI_t0) * 0.5 * KMI_et0 / KMI_t0,
}

# LSD SU(3) Nf=4, beta_F=6.6, nHYP staggered fermions (arXiv:1807.08411)
LSD4 = {
    "Nf": 4,
    "mq": np.array([0.003, 0.007, 0.015]),
    "s8t0": np.array([4.9779, 4.8478, 4.6390]),
    "es8t0": np.array([0.0010, 0.0020, 0.0022]),
    "Mpi_s8t0": np.array([0.48965, 0.7346, 1.044]),
    "eMpi_s8t0": np.array([0.00055, 0.0033, 0.011]),
    "Fpi_s8t0": np.array([0.17847, 0.2100, 0.23793]),
    "eFpi_s8t0": np.array([0.00095, 0.0011, 0.00084]),
    "Md_s8t0": np.array([1.03, 1.33, 1.61]),
    "eMd_s8t0": np.array([0.33, 0.26, 0.12]),
    "MN_s8t0": np.array([1.921, 2.298, 2.649]),
    "eMN_s8t0": np.array([0.070, 0.068, 0.022]),
    "Mrho_s8t0": np.array([1.461, 1.662, 1.9315]),
    "eMrho_s8t0": np.array([0.014, 0.016, 0.0029]),
}
for k in ("Mpi", "Fpi", "Md", "MN", "Mrho"):
    LSD4[k] = LSD4[k + "_s8t0"] / LSD4["s8t0"]
    LSD4["e" + k] = LSD4[k] * np.hypot(
        LSD4["e" + k + "_s8t0"] / LSD4[k + "_s8t0"], LSD4["es8t0"] / LSD4["s8t0"]
    )

# LatKMI SU(3) Nf=4, beta=3.8, HISQ (arXiv:2505.08658 Table sigma_Nf4.tex & t0.tex)
KMI4 = {
    "Nf": 4,
    "mq": np.array([0.01, 0.02, 0.03]),
    "Mpi": np.array([0.19731, 0.27927, 0.34384]),
    "eMpi": np.array([0.00026, 0.00026, 0.00024]),
    "Fpi": np.array([0.09039, 0.10487, 0.11555]) / math.sqrt(2.0),
    "eFpi": np.array([0.00017, 0.00013, 0.00012]) / math.sqrt(2.0),
    "Md": np.array([0.311, 0.498, 0.58]),
    "eMd": np.array([0.035, 0.049, 0.10]),
    "Mrho": np.array([0.526, 0.5931, 0.6549]),
    "eMrho": np.array([0.014, 0.0078, 0.0056]),
    "s8t0": np.sqrt(8.0 * np.array([1.4535, 1.3841, 1.3262])),
}

# ---------------------------------------------------------------------------
# 2. Exact analytical dEFT solver (V_Delta, V_4, V_3, and pure CFT m_D=0)
# ---------------------------------------------------------------------------

def solve_r_Vdelta(m_arr, y, Bpi, Delta, fpi2, P, md2_fd2, Nf):
    """
    Solve minimization equation for r = F_d/f_d = F_pi/f_pi in V_Delta(chi):
      (r^(4-y) - r^(Delta-y)) / (4 - Delta) = K * m
    where K = y * Nf * P * Bpi / md2_fd2.
    For Delta -> 4, reduces to:
      r^(4-y) * ln(r) = K * m  =>  r = exp( W_0((4-y) K m) / (4-y) ).
    Works for BOTH confining (Delta < 4, r >= 1) and conformal (Delta > 4, r <= 1).
    WAIT: check sign for conformal branch A>0, B<0, Delta>4:
      In conformal parametrization V(chi) = A chi^4 + B chi^Delta, r is replaced by
      unnormalized F_pi directly; see fit_AIP_unconstrained below.
    """
    K = y * Nf * (P**2) * Bpi / (fpi2 * md2_fd2)
    rhs = K * m_arr
    if abs(Delta - 4.0) < 1e-6:
        arg = (4.0 - y) * rhs
        if np.any(arg < 0):
            return None
        w = np.real(special.lambertw(arg, 0))
        return np.exp(w / (4.0 - y))
    a = 4.0 - y
    b = Delta - y
    if a <= 0:
        return None
    out = np.empty_like(m_arr, dtype=float)
    for i, target in enumerate(rhs):
        if target < 0:
            return None
        if Delta < 4.0:
            # g(r) = (r^a - r^b) / (4 - Delta) strictly increases from 0 (r=1) to +inf
            if target == 0:
                out[i] = 1.0
                continue
            hi = max(2.0, ((4.0 - Delta) * target + 1.0) ** (1.0 / a) * 2.0)
            def g(r):
                return (r**a - r**b) / (4.0 - Delta) - target
            while g(hi) < 0:
                hi *= 2.0
                if hi > 1e12:
                    return None
            out[i] = optimize.brentq(g, 1.0, hi, xtol=1e-13, rtol=1e-13)
        else:
            # Delta > 4 with fixed minimum at r=1: not the conformal branch;
            # g(r) = (r^b - r^a)/(Delta-4) for r >= 1
            if target == 0:
                out[i] = 1.0
                continue
            hi = max(2.0, ((Delta - 4.0) * target + 1.0) ** (1.0 / b) * 2.0)
            def g2(r):
                return (r**b - r**a) / (Delta - 4.0) - target
            while g2(hi) < 0:
                hi *= 2.0
                if hi > 1e12:
                    return None
            out[i] = optimize.brentq(g2, 1.0, hi, xtol=1e-13, rtol=1e-13)
    return out


def predict_Vdelta(mq, params, Nf, use_FS=False, use_MN=False, use_a0=False,
                   baryon_mode="LO"):
    """
    params = [y, Bpi, log_fpi2, P, md2_fd2, Delta] (+ [MB_fpi] if use_MN, + [cB] if NLO)
    Note: md2_fd2 = m_d^2 / f_d^2; f_pi^2 / f_d^2 = P; m_d / f_pi = sqrt(md2_fd2 / P).
    """
    y, Bpi, log_fpi2, P, md2_fd2, Delta = params[:6]
    if y <= 0.2 or y >= 3.95 or Bpi <= 0 or P <= 1e-6 or md2_fd2 <= 1e-10 or Delta <= 0.1:
        return None
    fpi2 = math.exp(log_fpi2)
    fpi = math.sqrt(fpi2)
    r = solve_r_Vdelta(mq, y, Bpi, Delta, fpi2, P, md2_fd2, Nf)
    if r is None:
        return None
    Fpi = fpi * r
    Mpi2 = 2.0 * Bpi * mq * r ** (y - 2.0)
    if np.any(Mpi2 <= 0):
        return None
    Mpi = np.sqrt(Mpi2)
    if abs(Delta - 4.0) < 1e-6:
        fac = 1.0 + (4.0 - y) * np.log(r)
    else:
        # Use expm1 for numerical stability near Delta -> 4
        eps = 4.0 - Delta
        lnr = np.log(r)
        fac = 1.0 + (Delta - y) * (-np.expm1(-eps * lnr) / eps)
    Md2 = md2_fd2 * (fpi2 / P) * (r**2) * fac
    if np.any(Md2 <= 0):
        return None
    Md = np.sqrt(Md2)
    out = {"Mpi": Mpi, "Fpi": Fpi, "Md": Md, "r": r}
    if use_FS:
        out["FS"] = 0.5 * y * Nf * (Mpi2 * Fpi / Md2) * math.sqrt(P)
    if use_a0:
        out["Mpi_a0"] = -(Mpi2 / (16.0 * math.pi * Fpi**2)) * (
            1.0 - (y - 2.0) ** 2 * P * (Mpi2 / Md2)
        )
    if use_MN:
        idx = 6
        MB_fpi = params[idx]
        if MB_fpi <= 0:
            return None
        if baryon_mode == "LO":
            out["MN"] = MB_fpi * Fpi
        elif baryon_mode == "NLO_mpisq":
            cB = params[idx + 1]
            out["MN"] = MB_fpi * Fpi * (1.0 + cB * Mpi2 / Fpi**2)
        elif baryon_mode == "NLO_mq":
            # M_B(m) = M_hat * (chi/f_d) + c_Bm * m * (chi/f_d)^(y-1)
            #        = MB_fpi * F_pi + c_Bm * M_pi^2 / F_pi * (1/(2 B_pi)) * F_pi
            # Note: m * r^(y-1) = (Mpi^2 / (2 Bpi)) * r = (Mpi^2 / (2 Bpi fpi)) * Fpi
            cBm = params[idx + 1]
            out["MN"] = MB_fpi * Fpi + cBm * mq * r ** (y - 1.0)
        if np.any(out["MN"] <= 0):
            return None
    return out


def fit_Vdelta(data, Delta_fixed=None, use_FS=False, use_MN=False, use_a0=False,
               eMd_key="eMd", baryon_mode="LO", n_starts=12, seed=42):
    rng = np.random.default_rng(seed)
    Nf = data["Nf"]
    mq = data["mq"]
    obs_keys = ["Mpi", "Fpi", "Md"]
    if use_FS:
        obs_keys.append("FS")
    if use_a0:
        obs_keys.append("Mpi_a0")
    if use_MN:
        obs_keys.append("MN")

    y_data = np.concatenate([data[k] for k in obs_keys])
    s_data = np.concatenate([
        data[eMd_key] if k == "Md" else data["e" + k] for k in obs_keys
    ])
    n_data = len(y_data)

    # Parameter vector packing
    def unpack(theta):
        y, Bpi, log_fpi2, P, md2_fd2 = theta[:5]
        idx = 5
        if Delta_fixed is None:
            Delta = theta[idx]
            idx += 1
        else:
            Delta = Delta_fixed
        full = [y, Bpi, log_fpi2, P, md2_fd2, Delta]
        if use_MN:
            full.append(theta[idx])
            idx += 1
            if baryon_mode != "LO":
                full.append(theta[idx])
                idx += 1
        return full

    def residuals(theta):
        full = unpack(theta)
        pred = predict_Vdelta(
            mq, full, Nf, use_FS=use_FS, use_MN=use_MN, use_a0=use_a0,
            baryon_mode=baryon_mode
        )
        if pred is None:
            return np.full(n_data, 1e6)
        vec = np.concatenate([pred[k] for k in obs_keys])
        return (vec - y_data) / s_data

    # Reasonable initial guesses
    f0_guess = max(data["Fpi"][0] * 0.3, 1e-4)
    MB_fpi_guess = float(np.mean(data["MN"] / data["Fpi"])) if use_MN else 10.8
    P_guess = 0.8 / Nf
    starts = []
    d_choices = [2.6, 3.1, 3.6, 3.9] if Delta_fixed is None else [Delta_fixed]
    logf_choices = [math.log(f0_guess**2), math.log((data["Fpi"][0] * 0.1)**2),
                    math.log((data["Fpi"][0] * 0.6)**2)]
    for i in range(n_starts):
        d0 = d_choices[i % len(d_choices)]
        lf = logf_choices[i % len(logf_choices)] + rng.normal(0, 0.3)
        y0 = 2.08 + rng.normal(0, 0.08)
        B0 = 2.4 * (data["Mpi"][0]**2 / (2.0 * data["mq"][0])) / 2.6 + rng.normal(0, 0.2)
        B0 = max(0.3, B0)
        P0 = max(0.02, P_guess * (1.0 + rng.normal(0, 0.2)))
        md20 = 1.5 * (1.0 if d0 < 3.7 else 0.35) * math.exp(rng.normal(0, 0.4))
        th = [y0, B0, lf, P0, md20]
        if Delta_fixed is None:
            th.append(d0)
        if use_MN:
            th.append(MB_fpi_guess * (1.0 + rng.normal(0, 0.05)))
            if baryon_mode != "LO":
                th.append(0.0)
        starts.append(np.array(th, dtype=float))

    # Bounds
    lb = [0.5, 1e-3, math.log(1e-18), 1e-4, 1e-6]
    ub = [3.8, 100.0, math.log(1.0), 5.0, 200.0]
    if Delta_fixed is None:
        lb.append(0.2)
        ub.append(3.9999)
    if use_MN:
        lb.append(0.5)
        ub.append(100.0)
        if baryon_mode == "NLO_mpisq":
            lb.append(-1.0)
            ub.append(1.0)
        elif baryon_mode == "NLO_mq":
            lb.append(-500.0)
            ub.append(500.0)

    best = None
    for th0 in starts:
        th0_c = np.clip(th0, np.array(lb) + 1e-6, np.array(ub) - 1e-6)
        try:
            res = optimize.least_squares(
                residuals, th0_c, bounds=(lb, ub), method="trf",
                ftol=1e-13, xtol=1e-13, gtol=1e-13, max_nfev=6000
            )
            chi2 = float(np.sum(res.fun**2))
            if best is None or chi2 < best["chi2"]:
                best = {"res": res, "chi2": chi2, "theta": res.x}
        except Exception:
            continue

    if best is None:
        return None

    full = unpack(best["theta"])
    y, Bpi, log_fpi2, P, md2_fd2, Delta = full[:6]
    fpi = math.exp(0.5 * log_fpi2)
    fd = fpi / math.sqrt(P)
    md = math.sqrt(md2_fd2) * fd
    pred = predict_Vdelta(
        mq, full, Nf, use_FS=use_FS, use_MN=use_MN, use_a0=use_a0,
        baryon_mode=baryon_mode
    )
    k = len(best["theta"])
    dof = n_data - k
    aic = best["chi2"] + 2 * k

    # Approximate covariance from Jacobian
    J = best["res"].jac
    try:
        cov = np.linalg.pinv(J.T @ J)
        err = np.sqrt(np.maximum(np.diag(cov), 0.0))
    except Exception:
        cov = None
        err = np.zeros(k)

    out = {
        "chi2": best["chi2"],
        "k": k,
        "n_data": n_data,
        "dof": dof,
        "aic": aic,
        "y": y,
        "Bpi": Bpi,
        "fpi2": fpi**2,
        "fpi": fpi,
        "P": P,
        "fd": fd,
        "md2_fd2": md2_fd2,
        "md": md,
        "md_fpi": md / fpi,
        "Delta": Delta,
        "r1": float(pred["r"][0]),
        "theta": best["theta"].tolist(),
        "err": err.tolist(),
        "obs_keys": obs_keys,
        "pred": {kk: pred[kk].tolist() for kk in pred},
        "Gamma_over_md_tree": (Nf**2 - 1) / (32.0 * math.pi) * md2_fd2,
    }
    if use_MN:
        MB_fpi = full[6]
        MB0 = MB_fpi * fpi
        out["MB_fpi"] = MB_fpi
        out["MB0"] = MB0
        out["mD_over_MB"] = md / MB0
        if baryon_mode != "LO":
            out["cB"] = full[7]
    return out


# ---------------------------------------------------------------------------
# 3. Unconstrained AIP (2512.16863) fit using Eqs. (1)-(3) across Delta=4
# ---------------------------------------------------------------------------

def fit_AIP_eqs123(data, use_FS=False, use_MN=False, eMd_key="eMd"):
    """
    Exact reproduction of arXiv:2512.16863 Appendix A (delta-method covariance):
      f1_i = M_pi^2 F_pi^(2-y) - C m_i = 0
      f2_i = M_pi^2/F_pi^2 - (2/(y Nf P^2)) [4A + Delta B (F_pi^2/P)^((Delta-4)/2)] = 0
      f3_i = M_d^2/F_pi^2 - (4(4-y)A/P) - (Delta(Delta-y)B/P)(F_pi^2/P)^((Delta-4)/2) = 0
    Plus optional:
      f4_i = F_S - (y Nf / 2) (M_pi^2 F_pi / M_d^2) sqrt(P) = 0
      f5_i = M_N / F_pi - MB_fpi = 0
    Works smoothly for BOTH Delta < 4 (confining) and Delta > 4 (conformal).
    """
    Nf = data["Nf"]
    mq = data["mq"]
    Mpi = data["Mpi"]
    Fpi = data["Fpi"]
    Md = data["Md"]
    eMpi = data["eMpi"]
    eFpi = data["eFpi"]
    eMd = data[eMd_key]
    n = len(mq)

    x_list = [Mpi, Fpi, Md]
    s_list = [eMpi, eFpi, eMd]
    if use_FS:
        x_list.append(data["FS"])
        s_list.append(data["eFS"])
    if use_MN:
        x_list.append(data["MN"])
        s_list.append(data["eMN"])
    X = np.concatenate(x_list)
    S = np.concatenate(s_list)
    n_obs_types = len(x_list)

    def f_vec(theta, x):
        y, C, Delta, P, A, B = theta[:6]
        mp = x[0:n]
        fp = x[n:2*n]
        md = x[2*n:3*n]
        fd_pow = (fp**2 / P) ** ((Delta - 4.0) / 2.0)
        f1 = mp**2 * fp**(2.0 - y) - C * mq
        f2 = mp**2 / fp**2 - (2.0 / (y * Nf * P**2)) * (4.0 * A + Delta * B * fd_pow)
        f3 = md**2 / fp**2 - (4.0 * (4.0 - y) * A / P) - (Delta * (Delta - y) * B / P) * fd_pow
        parts = [f1, f2, f3]
        idx = 3
        if use_FS:
            fs = x[idx*n:(idx+1)*n]
            idx += 1
            parts.append(fs - 0.5 * y * Nf * (mp**2 * fp / md**2) * math.sqrt(P))
        if use_MN:
            mn = x[idx*n:(idx+1)*n]
            idx += 1
            MB_fpi = theta[6]
            parts.append(mn / fp - MB_fpi)
        return np.concatenate(parts)

    def chi2_of(theta):
        y, C, Delta, P, A, B = theta[:6]
        if y <= 0.3 or y >= 3.8 or C <= 0 or Delta <= 0.2 or Delta >= 12.0 or P <= 1e-4:
            return 1e12
        if use_MN and theta[6] <= 0:
            return 1e12
        fv = f_vec(theta, X)
        # Compute O_{j,i} = df_i / dx_j via central finite differences
        # Block-diagonal per ensemble index i!
        chi2 = 0.0
        for i in range(n):
            idx_x = [t * n + i for t in range(n_obs_types)]
            O = np.zeros((n_obs_types, n_obs_types))
            for a, j in enumerate(idx_x):
                eps = 1e-6 * max(abs(X[j]), 1e-4)
                xp = X.copy()
                xm = X.copy()
                xp[j] += eps
                xm[j] -= eps
                df = (f_vec(theta, xp) - f_vec(theta, xm)) / (2.0 * eps)
                O[a, :] = df[idx_x]
            C_i = np.diag(S[idx_x] ** 2)
            Cbar = O.T @ C_i @ O
            fi = fv[idx_x]
            try:
                chi2 += float(fi @ np.linalg.solve(Cbar, fi))
            except np.linalg.LinAlgError:
                return 1e12
        return chi2

    # Multi-start Nelder-Mead / Powell
    starts = [
        [2.081, 7.16, 3.237, 0.1050, 0.527, -0.0328],
        [2.09, 6.0, 2.9, 0.102, 0.8, -0.08],
        [2.05, 8.0, 3.7, 0.10, 0.2, -0.01],
        [2.00, 6.0, 5.0, 0.11, 0.4, -0.01],
        [2.00, 6.0, 2.3, 0.11, 0.9, -0.2],
    ]
    if use_MN:
        mb0 = float(np.mean(data["MN"] / data["Fpi"]))
        starts = [s + [mb0] for s in starts]

    best = None
    for s in starts:
        r = optimize.minimize(chi2_of, s, method="Nelder-Mead",
                              options={"xatol": 1e-7, "fatol": 1e-7, "maxiter": 6000})
        r = optimize.minimize(chi2_of, r.x, method="Nelder-Mead",
                              options={"xatol": 1e-8, "fatol": 1e-8, "maxiter": 6000})
        if best is None or r.fun < best.fun:
            best = r

    y, C, Delta, P, A, B = best.x[:6]
    # Check if V(chi) = A chi^4 + B chi^Delta has a nonzero minimum (confining)
    has_min = (A > 0 and B < 0 and Delta < 4.0)
    out = {
        "chi2": float(best.fun),
        "k": len(best.x),
        "n_data": n * n_obs_types,
        "dof": n * n_obs_types - len(best.x),
        "y": float(y),
        "C": float(C),
        "Delta": float(Delta),
        "P": float(P),
        "A": float(A),
        "B": float(B),
        "phase_favored": "confining" if has_min else ("conformal" if (A > 0 and Delta > 4.0) else "other"),
    }
    if has_min:
        fd = (-Delta * B / (4.0 * A)) ** (1.0 / (4.0 - Delta))
        fpi = math.sqrt(P) * fd
        md2 = (4.0 - Delta) * 4.0 * A * fd**2
        md = math.sqrt(md2)
        out["fpi"] = float(fpi)
        out["fd"] = float(fd)
        out["md"] = float(md)
        out["md_fpi"] = float(md / fpi)
        out["md2_fd2"] = float(md2 / fd**2)
        out["r1"] = float(Fpi[0] / fpi)
        if use_MN:
            out["MB_fpi"] = float(best.x[6])
            out["MB0"] = float(best.x[6] * fpi)
            out["mD_over_MB"] = float(md / (best.x[6] * fpi))
    else:
        out["mD_over_MB"] = 0.0
    return out


# ---------------------------------------------------------------------------
# 4. Constrained m_D = 0 (mass-deformed CFT: V(chi) = A chi^4)
# ---------------------------------------------------------------------------

def fit_mD0_CFT(data, use_FS=False, use_MN=False, use_a0=False, eMd_key="eMd"):
    """
    Pure V(chi) = A chi^4 + R chi^y mass term (m_D = 0 in the chiral limit).
    Exact predictions: all dimensionful scales ~ m^{1/(4-y)} = m^{1/(1+gamma*)}.
    With LO dEFT couplings, R_{S,Nf} = sqrt((4-y)/y) and M_d/M_pi = sqrt(y(4-y) Nf P / 2).
    Also reports unconstrained mass-deformed CFT (independent C_{F_S}, C_a).
    """
    Nf = data["Nf"]
    mq = data["mq"]
    obs_keys = ["Mpi", "Fpi", "Md"]
    if use_FS:
        obs_keys.append("FS")
    if use_a0:
        obs_keys.append("Mpi_a0")
    if use_MN:
        obs_keys.append("MN")
    y_data = np.concatenate([data[k] for k in obs_keys])
    s_data = np.concatenate([data[eMd_key] if k == "Md" else data["e" + k] for k in obs_keys])

    # Case 1: Pure dEFT with V(chi) = A chi^4 (m_d = 0, predictions tied by dEFT)
    def res_dEFT_md0(theta):
        y, cP, cF, P = theta[:4]
        if y <= 0.5 or y >= 3.8 or cP <= 0 or cF <= 0 or P <= 1e-4:
            return np.full(len(y_data), 1e6)
        alpha = 1.0 / (4.0 - y)
        mp = cP * mq**alpha
        fp = cF * mq**alpha
        # From eta = alpha = y Nf P Mpi^2 / (2 Md^2) => Md^2 = (4-y) y Nf P Mpi^2 / 2
        md = mp * math.sqrt(0.5 * y * (4.0 - y) * Nf * P)
        parts = [mp, fp, md]
        idx = 4
        if use_FS:
            parts.append(fp / ((4.0 - y) * math.sqrt(P)))
        if use_a0:
            parts.append(-(mp**2 / (16.0 * math.pi * fp**2)) * (1.0 - (y - 2.0)**2 * P * (mp**2 / md**2)))
        if use_MN:
            parts.append(theta[idx] * fp)
        return (np.concatenate(parts) - y_data) / s_data

    th0 = [2.07, 2.1, 0.52, 0.11] + ([float(np.mean(data["MN"] / data["Fpi"]))] if use_MN else [])
    r1 = optimize.least_squares(res_dEFT_md0, th0, method="lm")
    chi2_1 = float(np.sum(r1.fun**2))
    k1 = len(th0)

    # Case 2: Generic mass-deformed CFT (independent amplitude for each observable)
    def res_gen_cft(theta):
        gamma = theta[0]
        if gamma <= -0.5 or gamma >= 5.0:
            return np.full(len(y_data), 1e6)
        alpha = 1.0 / (1.0 + gamma)
        parts = []
        for i, k in enumerate(obs_keys):
            parts.append(theta[1 + i] * mq**alpha)
        return (np.concatenate(parts) - y_data) / s_data

    th2 = [1.07]
    for k in obs_keys:
        th2.append(float(data[k][0] / mq[0]**(1.0 / 2.07)))
    r2 = optimize.least_squares(res_gen_cft, th2, method="lm")
    chi2_2 = float(np.sum(r2.fun**2))
    k2 = len(th2)

    return {
        "dEFT_Achi4": {
            "chi2": chi2_1, "k": k1, "n_data": len(y_data), "dof": len(y_data) - k1,
            "aic": chi2_1 + 2 * k1, "y": float(r1.x[0]), "gamma_star": float(3.0 - r1.x[0]),
            "P": float(r1.x[3]),
            "Md_over_Mpi": float(math.sqrt(0.5 * r1.x[0] * (4.0 - r1.x[0]) * Nf * r1.x[3])),
            "RS_pred": float(math.sqrt((4.0 - r1.x[0]) / r1.x[0])),
        },
        "generic_CFT": {
            "chi2": chi2_2, "k": k2, "n_data": len(y_data), "dof": len(y_data) - k2,
            "aic": chi2_2 + 2 * k2, "gamma_star": float(r2.x[0]),
            "amps": {obs_keys[i]: float(r2.x[1 + i]) for i in range(len(obs_keys))},
        },
    }


# ---------------------------------------------------------------------------
# 5. Extended 3-term potential V_3(chi) = A chi^4 + B chi^Delta + C2 chi^(2Delta-4)
#    (tests truncation sensitivity beyond V_Delta, cf. arXiv:2401.00267 eq. vfull)
# ---------------------------------------------------------------------------

def fit_V3(data, Delta_fixed=3.06, c2_ratio=0.5, use_FS=True, use_MN=True, eMd_key="eMd"):
    """
    Potential V_3(chi) = chi^4 [a0 + a1 (chi/fd)^(Delta-4) + a2 (chi/fd)^(2(Delta-4))]
    with fixed relative quadratic spurion coefficient c2_ratio = a2 / (a1^2 / |a0|)?
    Simpler & cleaner: fix dimensionless epsilon_2 = a2 * fd^(2(Delta-4)) / (m_d^2 / ((4-Delta)fd^2))
    Specifically define u = chi / f_d, eps = 4 - Delta > 0:
      V_3(u) / (m_d^2 f_d^2) = [u^4 / (4 eps)] [1 - (4/Delta) u^(-eps) + kappa * (u^(-2 eps) - (2-eps/2)*?)]
    Parameterize cleanly so u=1 is minimum (V_3'(1)=0) and V_3''(1)=m_d^2 f_d^2:
      V_3(u) = c0 u^4 + c1 u^(4-eps) + c2 u^(4-2eps)
    Given kappa = c2 / m_d^2 (dimensionless) and eps = 4 - Delta:
      V_3'(1) = 4 c0 + (4-eps) c1 + (4-2eps) c2 = 0
      V_3''(1) = 12 c0 + (4-eps)(3-eps) c1 + (4-2eps)(3-2eps) c2 = m_d^2
    Wait: subtract 3*V_3'(1) from V_3''(1):
      -eps(4-eps) c1 - 2eps(4-2eps) c2 = m_d^2
      => c1 = -[m_d^2 + 2eps(4-2eps) c2] / [eps(4-eps)]
      => c0 = [m_d^2 + eps(4-2eps) c2] / [4 eps]
    Check kappa=0: c0 = m_d^2/(4 eps), c1 = -m_d^2/(eps Delta) -> exact V_Delta!
    """
    Nf = data["Nf"]
    mq = data["mq"]
    eps = 4.0 - Delta_fixed
    obs_keys = ["Mpi", "Fpi", "Md"]
    if use_FS:
        obs_keys.append("FS")
    if use_MN:
        obs_keys.append("MN")
    y_data = np.concatenate([data[k] for k in obs_keys])
    s_data = np.concatenate([data[eMd_key] if k == "Md" else data["e" + k] for k in obs_keys])

    def predict_v3(theta):
        y, Bpi, log_fpi2, P, md2_fd2, MB_fpi = theta[:6]
        if y <= 0.5 or y >= 3.8 or Bpi <= 0 or P <= 1e-4 or md2_fd2 <= 1e-6 or MB_fpi <= 0:
            return None
        fpi2 = math.exp(log_fpi2)
        fpi = math.sqrt(fpi2)
        # dimensionless coeffs per unit (m_d^2 f_d^2)
        kap = c2_ratio
        c1 = -(1.0 + 2.0 * eps * (4.0 - 2.0 * eps) * kap) / (eps * (4.0 - eps))
        c0 = (1.0 + eps * (4.0 - 2.0 * eps) * kap) / (4.0 * eps)
        c2 = kap
        # V'(r) / (m_d^2 f_d) = 4 c0 r^3 + (4-eps) c1 r^(3-eps) + (4-2eps) c2 r^(3-2eps)
        # Minimization: r^(1-y) V'(r)/(m_d^2 f_d) = (y Nf P^2 Bpi / (fpi2 * md2_fd2)) * m
        K = y * Nf * (P**2) * Bpi / (fpi2 * md2_fd2)
        def g(r):
            return (4*c0*r**(4-y) + (4-eps)*c1*r**(4-eps-y) + (4-2*eps)*c2*r**(4-2*eps-y))
        def dg(r):
            return (4*(4-y)*c0*r**(3-y) + (4-eps)*(4-eps-y)*c1*r**(3-eps-y)
                    + (4-2*eps)*(4-2*eps-y)*c2*r**(3-2*eps-y))
        r_arr = np.empty_like(mq)
        for i, m in enumerate(mq):
            targ = K * m
            # find bracket r >= 1 with strictly increasing g(r)
            if dg(1.0) <= 0:
                return None
            hi = 1.5
            while g(hi) < targ:
                if dg(hi) <= 0:
                    return None
                hi *= 1.5
                if hi > 1e8:
                    return None
            r_arr[i] = optimize.brentq(lambda r: g(r) - targ, 1.0, hi, xtol=1e-13)
        Fpi = fpi * r_arr
        Mpi2 = 2.0 * Bpi * mq * r_arr**(y - 2.0)
        Mpi = np.sqrt(Mpi2)
        Md2 = md2_fd2 * (fpi2 / P) * r_arr**(y - 1.0) * dg(r_arr)
        if np.any(Md2 <= 0):
            return None
        Md = np.sqrt(Md2)
        out = {"Mpi": Mpi, "Fpi": Fpi, "Md": Md, "r": r_arr}
        if use_FS:
            out["FS"] = 0.5 * y * Nf * (Mpi2 * Fpi / Md2) * math.sqrt(P)
        if use_MN:
            out["MN"] = MB_fpi * Fpi
        return out

    def resid(theta):
        pred = predict_v3(theta)
        if pred is None:
            return np.full(len(y_data), 1e6)
        return (np.concatenate([pred[k] for k in obs_keys]) - y_data) / s_data

    th0 = [2.09, 2.45, math.log(6e-5), 0.102, 1.9, float(np.mean(data["MN"] / data["Fpi"]))]
    lb = [0.5, 1e-3, math.log(1e-16), 1e-4, 1e-5, 0.5]
    ub = [3.8, 100.0, math.log(1.0), 5.0, 200.0, 100.0]
    res = optimize.least_squares(resid, th0, bounds=(lb, ub), method="trf", ftol=1e-12, xtol=1e-12)
    pred = predict_v3(res.x)
    if pred is None:
        return None
    fpi = math.exp(0.5 * res.x[2])
    md = math.sqrt(res.x[4] / res.x[3]) * fpi
    MB0 = res.x[5] * fpi
    return {
        "Delta": Delta_fixed, "kappa": c2_ratio,
        "chi2": float(np.sum(res.fun**2)), "dof": len(y_data) - 6,
        "mD_over_MB": float(md / MB0), "md_fpi": float(md / fpi),
        "r1": float(pred["r"][0]), "fpi": float(fpi), "P": float(res.x[3]),
        "y": float(res.x[0]),
    }


# ---------------------------------------------------------------------------
# 6. Chiral-limit (M_pi=0) SU(N_f) singlet pi-pi scattering & pole finder
# ---------------------------------------------------------------------------

def t00_LO_chiral(s, Nf, fpi, fd, md, include_tu=True):
    """
    LO dEFT flavor-singlet J=0 pi-pi partial wave at M_pi = 0.
    Normalized so elastic unitarity is Im T_0^0(s) = |T_0^0(s)|^2 for s > 0.
    """
    weinberg = Nf * s / fpi**2
    s_ch = (Nf**2 - 1) * s**2 / (fd**2 * (md**2 - s))
    tu_ch = 0.0
    if include_tu:
        z = s / md**2
        # For small |z|, avoid catastrophic cancellation in log(1+z)/z
        if abs(z) < 1e-4:
            tu_int = s**2 / (3.0 * md**2) * (1.0 - 0.75 * z + 0.6 * z**2)
        else:
            tu_int = 0.5 * s - md**2 + (md**4 / s) * np.log(1.0 + z)
        tu_ch = 2.0 * tu_int / fd**2
    return (weinberg + s_ch + tu_ch) / (32.0 * math.pi)


def find_all_kmatrix_poles(Nf, fpi, fd, md, include_tu=True):
    """Find all distinct 2nd-sheet poles of 1 - i t_0^0(s) = 0 with Im s < 0, Re sqrt(s) >= 0."""
    def f(vec):
        s = complex(vec[0], vec[1])
        val = 1.0 - 1j * t00_LO_chiral(s, Nf, fpi, fd, md, include_tu=include_tu)
        return [val.real, val.imag]

    gamma_tree = (Nf**2 - 1) / (32.0 * math.pi) * md**3 / fd**2 if md < 1e3 else 0.0
    scale = min(md, 15.0 * fpi) if md < 1e3 else 15.0 * fpi
    guesses = [
        (md**2, -md * min(gamma_tree, md)) if md < 1e3 else (0.0, -32.0 * math.pi * fpi**2 / Nf),
        (0.0, -32.0 * math.pi * fpi**2 / Nf),
    ]
    # Grid of starting guesses covering Re(sqrt(s)) in [0.05, 1.5]*scale and -Im(sqrt(s)) in [0.01, 1.0]*scale
    for er in np.linspace(0.05, 1.4, 7):
        for ei in np.linspace(0.01, 0.8, 6):
            w = complex(er * scale, -ei * scale)
            s = w * w
            if s.imag < -1e-6:
                guesses.append((s.real, s.imag))
    roots = []
    for g in guesses:
        sol = optimize.root(f, g, method="hybr", tol=1e-13)
        if sol.success and sol.x[1] < -1e-10:
            s_root = complex(sol.x[0], sol.x[1])
            if np.linalg.norm(f(sol.x)) < 1e-9:
                w = np.sqrt(s_root)
                if w.real >= 0 and w.imag < 0:
                    if not any(abs(w - prev) < 1e-5 * max(scale, fpi) for prev in roots):
                        roots.append(w)
    roots.sort(key=lambda w: w.real)
    return [
        {"m_pole": float(w.real), "Gamma_pole": float(-2.0 * w.imag),
         "m_pole_over_md": float(w.real / md) if md < 1e3 else None,
         "Gamma_over_mpole": float(-2.0 * w.imag / w.real)}
        for w in roots
    ]


def find_kmatrix_pole(Nf, fpi, fd, md, include_tu=True):
    """Return the lightest (smallest Re sqrt(s)) 2nd-sheet pole of 1 - i t_0^0(s) = 0."""
    poles = find_all_kmatrix_poles(Nf, fpi, fd, md, include_tu=include_tu)
    return poles[0] if poles else None


def find_bubble_pole(Nf, fpi, fd, md, mu):
    """
    One-loop massless-pion bubble resummation of the dilaton self-energy:
      D^{-1}(s) = s - m_d^2 - [(N_f^2 - 1) / (32 pi^2)] (s^2 / f_d^2) * [ln_II(-s/mu^2) - 1]
    where on sheet II (Im s < 0, continued downward across the cut s > 0):
      ln_II(-s/mu^2) = ln(|s|/mu^2) + i * (arg(s) - pi)  with arg(s) in (-pi, 0).
    Check: as s -> |s| - i0^+ (arg -> 0^-), Im ln_II = -pi, so
      Im D^{-1} = + (N_f^2-1)/(32 pi) * s^2 / f_d^2 = + m_d * Gamma_tree > 0.
    The -1 matches the standard MSbar-like B_0 finite part (we also scan c_sub = 0).
    """
    coeff = (Nf**2 - 1) / (32.0 * math.pi**2 * fd**2)

    def Dinv(s, c_sub=0.0):
        # s = |s| e^{i phi} with phi in (-pi, 0) on sheet II
        mag = abs(s)
        phi = math.atan2(s.imag, s.real)
        if phi >= 0:
            phi -= 2.0 * math.pi
        ln_II = complex(math.log(mag / mu**2), phi - math.pi)
        return s - md**2 - coeff * s**2 * (ln_II - c_sub)

    out = {}
    for label, c_sub in [("c0", 0.0), ("c1", 1.0)]:
        def f(vec):
            val = Dinv(complex(vec[0], vec[1]), c_sub=c_sub)
            return [val.real, val.imag]
        gamma_tree = (Nf**2 - 1) / (32.0 * math.pi) * md**3 / fd**2
        guesses = [
            (md**2, -md * min(gamma_tree, md)),
            (0.6 * md**2, -0.4 * md**2),
            (0.3 * md**2, -0.3 * md**2),
            (0.8 * md**2, -0.1 * md**2),
            (0.1 * md**2, -0.2 * md**2),
        ]
        roots = []
        for g in guesses:
            sol = optimize.root(f, g, method="hybr", tol=1e-13)
            if sol.success and sol.x[1] < -1e-12 and sol.x[0] > -0.5 * md**2:
                s_r = complex(sol.x[0], sol.x[1])
                if abs(Dinv(s_r, c_sub=c_sub)) < 1e-9 * md**2:
                    w = np.sqrt(s_r)
                    if w.real > 0 and w.imag < 0:
                        if not any(abs(w - prev) < 1e-6 * md for prev in roots):
                            roots.append(w)
        if roots:
            roots.sort(key=lambda w: abs(w))
            w = roots[0]
            out[label] = {"m_pole": float(w.real), "Gamma_pole": float(-2.0 * w.imag),
                          "m_pole_over_md": float(w.real / md),
                          "Gamma_over_mpole": float(-2.0 * w.imag / w.real)}
        else:
            out[label] = None
    return out


# ---------------------------------------------------------------------------
# 7. Parametric bootstrap (with MC sample-size convergence check)
# ---------------------------------------------------------------------------

def run_bootstrap(data, Delta_fixed=None, use_FS=True, use_MN=True, use_a0=False,
                  eMd_key="eMd", n_boot=400, seed=12345):
    rng = np.random.default_rng(seed)
    obs_keys = ["Mpi", "Fpi", "Md"]
    if use_FS:
        obs_keys.append("FS")
    if use_a0:
        obs_keys.append("Mpi_a0")
    if use_MN:
        obs_keys.append("MN")

    base = fit_Vdelta(data, Delta_fixed=Delta_fixed, use_FS=use_FS, use_MN=use_MN,
                      use_a0=use_a0, eMd_key=eMd_key, n_starts=12, seed=42)
    samples_mD_MB = []
    samples_md_fpi = []
    samples_Delta = []
    samples_r1 = []
    samples_Gamma = []
    n_fail = 0
    for b in range(n_boot):
        d = {k: v.copy() if isinstance(v, np.ndarray) else v for k, v in data.items()}
        for k in obs_keys:
            ek = eMd_key if k == "Md" else "e" + k
            d[k] = data[k] + rng.normal(0.0, data[ek])
            if k != "Mpi_a0" and np.any(d[k] <= 0):
                d[k] = np.maximum(d[k], 1e-4)
        # Warm start from base solution (fast & accurate)
        Nf = d["Nf"]
        mq = d["mq"]
        y_data = np.concatenate([d[k] for k in obs_keys])
        s_data = np.concatenate([d[eMd_key] if k == "Md" else d["e" + k] for k in obs_keys])
        n_data = len(y_data)
        def unpack(theta):
            y, Bpi, log_fpi2, P, md2_fd2 = theta[:5]
            idx = 5
            Delta = theta[idx] if Delta_fixed is None else Delta_fixed
            if Delta_fixed is None:
                idx += 1
            full = [y, Bpi, log_fpi2, P, md2_fd2, Delta]
            if use_MN:
                full.append(theta[idx])
            return full
        def resid(theta):
            pred = predict_Vdelta(mq, unpack(theta), Nf, use_FS=use_FS, use_MN=use_MN, use_a0=use_a0)
            if pred is None:
                return np.full(n_data, 1e6)
            return (np.concatenate([pred[k] for k in obs_keys]) - y_data) / s_data
        lb = [0.5, 1e-3, math.log(1e-18), 1e-4, 1e-6]
        ub = [3.8, 100.0, math.log(1.0), 5.0, 200.0]
        if Delta_fixed is None:
            lb.append(0.2)
            ub.append(3.9999)
        if use_MN:
            lb.append(0.5)
            ub.append(100.0)
        th0 = np.clip(np.array(base["theta"]), np.array(lb) + 1e-6, np.array(ub) - 1e-6)
        try:
            res = optimize.least_squares(resid, th0, bounds=(lb, ub), method="trf",
                                         ftol=1e-10, xtol=1e-10, max_nfev=2000)
            full = unpack(res.x)
            pred = predict_Vdelta(mq, full, Nf, use_FS=use_FS, use_MN=use_MN, use_a0=use_a0)
            if pred is None or np.sum(res.fun**2) > base["chi2"] + 50.0:
                n_fail += 1
                continue
            y, Bpi, log_fpi2, P, md2_fd2, Delta = full[:6]
            fpi = math.exp(0.5 * log_fpi2)
            md = math.sqrt(md2_fd2 / P) * fpi
            samples_md_fpi.append(md / fpi)
            samples_Delta.append(Delta)
            samples_r1.append(float(pred["r"][0]))
            samples_Gamma.append((Nf**2 - 1) / (32.0 * math.pi) * md2_fd2)
            if use_MN:
                samples_mD_MB.append(md / (full[6] * fpi))
        except Exception:
            n_fail += 1
    def stats(arr):
        a = np.array(arr)
        return {
            "median": float(np.median(a)),
            "p16": float(np.percentile(a, 15.865)),
            "p84": float(np.percentile(a, 84.135)),
            "p2.5": float(np.percentile(a, 2.5)),
            "p97.5": float(np.percentile(a, 97.5)),
            "mean": float(np.mean(a)),
            "std": float(np.std(a)),
            "n": len(a),
        }
    return {
        "n_boot": n_boot, "n_fail": n_fail,
        "mD_over_MB": stats(samples_mD_MB) if use_MN else None,
        "md_fpi": stats(samples_md_fpi),
        "Delta": stats(samples_Delta),
        "r1": stats(samples_r1),
        "Gamma_over_md": stats(samples_Gamma),
        "_raw_mD_MB": samples_mD_MB,
    }


def slice_data(data, idx):
    out = {}
    for k, v in data.items():
        if isinstance(v, np.ndarray):
            out[k] = v[idx]
        else:
            out[k] = v
    return out


# ---------------------------------------------------------------------------
# Main execution
# ---------------------------------------------------------------------------

def main():
    results = {}

    print("=================================================================")
    print("STEP 1: VERIFY EXACT ANALYTICAL IDENTITIES")
    print("=================================================================")
    # Check V_Delta exact master formula:
    #   (m_D/f_pi) / (M_d(m)/F_pi(m)) = sqrt(1 - (Delta - y) * eta(m))
    #   r(m) = [(1 - (Delta - y) * eta) / (1 - (4 - y) * eta)]^(1/(4 - Delta))
    #   R_{S,Nf} = 1/sqrt(y * eta) = sqrt((4-y)/y) * sqrt(1 + x^2)
    max_err_master = 0.0
    max_err_r = 0.0
    max_err_RS = 0.0
    max_err_FH = 0.0
    for Delta in [1.5, 2.09, 3.06, 3.5, 3.9, 3.9999999]:
        y = 2.09
        Nf = 8
        P = 0.1023
        Bpi = 2.45
        fpi2 = 6.1e-5
        md2_fd2 = 1.94
        mq = np.array([1e-5, 1e-4, 1.25e-3, 5e-3])
        pred = predict_Vdelta(mq, [y, Bpi, math.log(fpi2), P, md2_fd2, Delta], Nf, use_FS=True)
        eta = 0.5 * y * Nf * P * (pred["Mpi"]**2 / pred["Md"]**2)
        fpi = math.sqrt(fpi2)
        md = math.sqrt(md2_fd2 / P) * fpi
        # Master formula check
        lhs1 = (md / fpi) / (pred["Md"] / pred["Fpi"])
        rhs1 = np.sqrt(1.0 - (Delta - y) * eta)
        max_err_master = max(max_err_master, float(np.max(np.abs(lhs1 - rhs1))))
        # r(m) check
        if abs(Delta - 4.0) < 1e-4:
            rhs2 = np.exp(eta / (1.0 - (4.0 - y) * eta))
        else:
            rhs2 = ((1.0 - (Delta - y) * eta) / (1.0 - (4.0 - y) * eta)) ** (1.0 / (4.0 - Delta))
        max_err_r = max(max_err_r, float(np.max(np.abs(pred["r"] - rhs2) / pred["r"])))
        # R_{S,Nf} check
        RS_def = math.sqrt(Nf / 2.0) * pred["Mpi"] * pred["Fpi"] / (pred["Md"] * pred["FS"])
        RS_eta = 1.0 / np.sqrt(y * eta)
        md_gmor2 = (4.0 - y) * y * (Nf / 2.0) * pred["Mpi"]**2 * pred["Fpi"]**2 / (pred["Fpi"]**2 / P)
        x2 = (pred["Md"]**2 - md_gmor2) / md_gmor2
        RS_x = np.sqrt((4.0 - y) / y) * np.sqrt(1.0 + x2)
        max_err_RS = max(max_err_RS, float(np.max(np.abs(RS_def - RS_eta))),
                         float(np.max(np.abs(RS_def - RS_x))))
        # Numerical derivative d ln Fpi / d ln m = eta
        eps = 1e-6
        pred_p = predict_Vdelta(mq * (1 + eps), [y, Bpi, math.log(fpi2), P, md2_fd2, Delta], Nf)
        pred_m = predict_Vdelta(mq * (1 - eps), [y, Bpi, math.log(fpi2), P, md2_fd2, Delta], Nf)
        dlnF = (np.log(pred_p["Fpi"]) - np.log(pred_m["Fpi"])) / (2 * eps)
        max_err_FH = max(max_err_FH, float(np.max(np.abs(dlnF - eta))))
    print(f"Max err master formula: {max_err_master:.2e}")
    print(f"Max err r(m) formula  : {max_err_r:.2e}")
    print(f"Max err R_S formula   : {max_err_RS:.2e}")
    print(f"Max err dlnF/dlnm=eta : {max_err_FH:.2e}")
    results["identity_checks"] = {
        "max_err_master": max_err_master, "max_err_r": max_err_r,
        "max_err_RS": max_err_RS, "max_err_FH": max_err_FH,
    }

    print("\n=================================================================")
    print("STEP 2: REPRODUCE PUBLISHED BENCHMARK FITS")
    print("=================================================================")
    rep_2512 = fit_AIP_eqs123(LSD23, use_FS=False, use_MN=False)
    print(f"arXiv:2512.16863 Table I check: chi2/dof={rep_2512['chi2']:.3f}/{rep_2512['dof']} "
          f"(pub 2.70/9), y={rep_2512['y']:.3f} (2.081), C={rep_2512['C']:.2f} (7.16), "
          f"Delta={rep_2512['Delta']:.3f} (3.237), P={rep_2512['P']:.4f} (0.1050), "
          f"A={rep_2512['A']:.3f} (0.527), B={rep_2512['B']:.4f} (-0.0328)")
    rep_2305 = fit_Vdelta(LSD23, use_FS=True, use_MN=False, use_a0=True)
    print(f"arXiv:2305.03665 Table I check: chi2/dof={rep_2305['chi2']:.2f}/{rep_2305['dof']} "
          f"(pub 21.3/19), y={rep_2305['y']:.3f} (2.091), Bpi={rep_2305['Bpi']:.2f} (2.45), "
          f"Delta={rep_2305['Delta']:.2f} (3.06), fpi2={rep_2305['fpi2']:.2e} (6.1e-5), "
          f"P={rep_2305['P']:.4f} (0.1023), md2/fd2={rep_2305['md2_fd2']:.2f} (1.94)")
    rep_2401_v4 = fit_Vdelta(LSD23, Delta_fixed=4.0, use_FS=True, use_MN=False, use_a0=True)
    print(f"arXiv:2401.00267 V_4 check    : chi2/dof={rep_2401_v4['chi2']:.2f}/{rep_2401_v4['dof']} "
          f"(pub 26.7/20), y={rep_2401_v4['y']:.3f} (2.087), Bpi={rep_2401_v4['Bpi']:.2f} (2.16), "
          f"fpi2={rep_2401_v4['fpi2']:.2e} (3.0e-6), P={rep_2401_v4['P']:.4f} (0.1011), "
          f"md2/fd2={rep_2401_v4['md2_fd2']:.3f} (0.499)")
    results["reproductions"] = {"AIP2512": rep_2512, "LSD2305_LO": rep_2305, "Ingoldby2401_V4": rep_2401_v4}

    print("\n=================================================================")
    print("STEP 3: POTENTIAL-INDEPENDENT DIAGNOSTICS (R_S, eta, M_d/F_pi)")
    print("=================================================================")
    RS_vals = np.sqrt(8.0 / 2.0) * LSD23["Mpi"] * LSD23["Fpi"] / (LSD23["Md"] * LSD23["FS"])
    eRS_vals = RS_vals * np.sqrt(
        (LSD23["eMpi"]/LSD23["Mpi"])**2 + (LSD23["eFpi"]/LSD23["Fpi"])**2 +
        (LSD23["eMd"]/LSD23["Md"])**2 + (LSD23["eFS"]/LSD23["FS"])**2
    )
    print("LSD Nf=8 R_{S,8}(m_q), M_d/F_pi, M_d/M_N:")
    diag_lsd = []
    for i in range(5):
        eta_est = np.nan
        if i < 4:
            eta_est = float(np.log(LSD23["Fpi"][i+1]/LSD23["Fpi"][i]) / np.log(LSD23["mq"][i+1]/LSD23["mq"][i]))
        mn_fpi = float(LSD23["MN_s8t0"][i] / LSD23["Fpi18_s8t0"][i])
        md_mn = float(LSD23["Md"][i] / LSD23["MN"][i])
        md_fpi = float(LSD23["Md"][i] / LSD23["Fpi"][i])
        emd_fpi = md_fpi * math.hypot(LSD23["eMd"][i]/LSD23["Md"][i], LSD23["eFpi"][i]/LSD23["Fpi"][i])
        row = {
            "mq": float(LSD23["mq"][i]), "RS": float(RS_vals[i]), "eRS": float(eRS_vals[i]),
            "Md_over_Fpi": md_fpi, "eMd_over_Fpi": float(emd_fpi),
            "MN_over_Fpi_18": mn_fpi, "Md23_over_MN18": md_mn,
            "Md_over_Mpi": float(LSD23["Md"][i] / LSD23["Mpi"][i]),
            "Mpi_over_Fpi": float(LSD23["Mpi"][i] / LSD23["Fpi"][i]),
            "dlnF_dlnm_fwd": eta_est,
        }
        diag_lsd.append(row)
        print(f"  mq={row['mq']:.5f}: RS={row['RS']:.3f}({int(round(row['eRS']*1000))})  "
              f"Md/Fpi={row['Md_over_Fpi']:.3f}({int(round(row['eMd_over_Fpi']*1000))})  "
              f"MN/Fpi={row['MN_over_Fpi_18']:.2f}  Md/MN={row['Md23_over_MN18']:.3f}  "
              f"Md/Mpi={row['Md_over_Mpi']:.3f}")
    # Also compute weighted mean and slope of R_{S,8} vs m_q
    w = 1.0 / eRS_vals**2
    RS_const = float(np.sum(w * RS_vals) / np.sum(w))
    chi2_RS_const = float(np.sum(w * (RS_vals - RS_const)**2))
    # Linear fit RS = a + b * mq
    A_lin = np.vstack([np.ones(5), LSD23["mq"]]).T
    cov_lin = np.linalg.inv(A_lin.T @ np.diag(w) @ A_lin)
    beta_lin = cov_lin @ A_lin.T @ np.diag(w) @ RS_vals
    chi2_RS_lin = float(np.sum(w * (RS_vals - A_lin @ beta_lin)**2))
    # Compare with m_D=0 prediction at y=2.091: sqrt((4-y)/y)=0.955, and at y=2: 1.000
    chi2_RS_md0_y2 = float(np.sum(w * (RS_vals - 1.0)**2))
    chi2_RS_md0_y209 = float(np.sum(w * (RS_vals - math.sqrt((4.0-2.091)/2.091))**2))
    print(f"  R_{{S,8}} const fit: {RS_const:.3f}+/-{math.sqrt(1/np.sum(w)):.3f}, chi2/dof={chi2_RS_const:.2f}/4")
    print(f"  R_{{S,8}} lin fit  : a={beta_lin[0]:.3f}+/-{math.sqrt(cov_lin[0,0]):.3f}, b={beta_lin[1]:.1f}+/-{math.sqrt(cov_lin[1,1]):.1f}, chi2/dof={chi2_RS_lin:.2f}/3")
    print(f"  R_{{S,8}} vs m_D=0 : chi2(y=2)={chi2_RS_md0_y2:.2f}/5, chi2(y=2.091)={chi2_RS_md0_y209:.2f}/5")
    # Potential-independent baryon Feynman-Hellmann slope test:
    #   eta_F = dlnF/dlnm, eta_B = dlnM_N/dlnm, eta_rho = dlnM_rho/dlnm, eta_S = (y Nf P/2)(Mpi/Md)^2
    slope_rows = []
    print("  Log-slope test (LSD23_FV largest-vol M_N):")
    for i in range(4):
        dlnm = math.log(LSD23_FV["mq"][i+1] / LSD23_FV["mq"][i])
        eF = math.log(LSD23_FV["Fpi"][i+1] / LSD23_FV["Fpi"][i]) / dlnm
        eeF = math.hypot(LSD23_FV["eFpi"][i+1]/LSD23_FV["Fpi"][i+1], LSD23_FV["eFpi"][i]/LSD23_FV["Fpi"][i]) / dlnm
        eB = math.log(LSD23_FV["MN"][i+1] / LSD23_FV["MN"][i]) / dlnm
        eeB = math.hypot(LSD23_FV["eMN"][i+1]/LSD23_FV["MN"][i+1], LSD23_FV["eMN"][i]/LSD23_FV["MN"][i]) / dlnm
        eR = math.log(LSD23_FV["Mrho"][i+1] / LSD23_FV["Mrho"][i]) / dlnm
        eeR = math.hypot(LSD23_FV["eMrho"][i+1]/LSD23_FV["Mrho"][i+1], LSD23_FV["eMrho"][i]/LSD23_FV["Mrho"][i]) / dlnm
        # From R_S = 1/sqrt(y * eta_S) => eta_S = 1/(y * R_S^2) at midpoint using y=2.09
        eS_i = 1.0 / (2.09 * RS_vals[i]**2)
        eS_j = 1.0 / (2.09 * RS_vals[i+1]**2)
        eS = 0.5 * (eS_i + eS_j)
        sr = {"m_lo": float(LSD23_FV["mq"][i]), "m_hi": float(LSD23_FV["mq"][i+1]),
              "eta_F": float(eF), "e_eta_F": float(eeF),
              "eta_B": float(eB), "e_eta_B": float(eeB),
              "eta_rho": float(eR), "e_eta_rho": float(eeR),
              "eta_S_mid": float(eS)}
        slope_rows.append(sr)
        print(f"    [{sr['m_lo']:.5f},{sr['m_hi']:.5f}]: eta_F={eF:.3f}({eeF:.3f})  "
              f"eta_B={eB:.3f}({eeB:.3f})  eta_rho={eR:.3f}({eeR:.3f})  eta_S={eS:.3f}")
    # Also test LSD23_FV with V_Delta & V_4 (25 pts)
    print("  LSD23_FV (largest-vol M_N, 25 pts) fits:")
    fv_VD = fit_Vdelta(LSD23_FV, use_FS=True, use_MN=True, n_starts=16)
    fv_V4 = fit_Vdelta(LSD23_FV, Delta_fixed=4.0, use_FS=True, use_MN=True, n_starts=16)
    print(f"    FV VDelta_25: chi2/dof={fv_VD['chi2']:.2f}/{fv_VD['dof']} Delta={fv_VD['Delta']:.3f} "
          f"mD/MB={fv_VD['mD_over_MB']:.3f} r1={fv_VD['r1']:.2f} MB/fpi={fv_VD['MB_fpi']:.2f}")
    print(f"    FV V4_25    : chi2/dof={fv_V4['chi2']:.2f}/{fv_V4['dof']} "
          f"mD/MB={fv_V4['mD_over_MB']:.3f} r1={fv_V4['r1']:.2f} MB/fpi={fv_V4['MB_fpi']:.2f}")
    results["diagnostics_LSD"] = {
        "rows": diag_lsd, "RS_const": RS_const, "chi2_RS_const": chi2_RS_const,
        "RS_lin_a": float(beta_lin[0]), "RS_lin_ea": float(math.sqrt(cov_lin[0,0])),
        "RS_lin_b": float(beta_lin[1]), "RS_lin_eb": float(math.sqrt(cov_lin[1,1])),
        "chi2_RS_lin": chi2_RS_lin, "chi2_RS_md0_y2": chi2_RS_md0_y2,
        "chi2_RS_md0_y209": chi2_RS_md0_y209,
        "slope_rows_FV": slope_rows,
        "LSD_FV_VDelta_25": fv_VD, "LSD_FV_V4_25": fv_V4,
    }

    print("\nLatKMI Nf=8 M_d/F_pi(LSD conv), M_N/F_pi, M_d/M_N:")
    diag_kmi = []
    for i in range(7):
        md_fpi = float(LATKMI["Md"][i] / LATKMI["Fpi"][i])
        emd_fpi = md_fpi * math.hypot(LATKMI["eMd_tot"][i]/LATKMI["Md"][i], LATKMI["eFpi"][i]/LATKMI["Fpi"][i])
        mn_fpi = float(LATKMI["MN"][i] / LATKMI["Fpi"][i])
        md_mn = float(LATKMI["Md"][i] / LATKMI["MN"][i])
        row = {
            "mq": float(LATKMI["mq"][i]), "Md_over_Fpi": md_fpi, "eMd_over_Fpi": float(emd_fpi),
            "MN_over_Fpi": mn_fpi, "Md_over_MN": md_mn,
            "Md_over_Mpi": float(LATKMI["Md"][i] / LATKMI["Mpi"][i]),
            "Mpi_over_Fpi": float(LATKMI["Mpi"][i] / LATKMI["Fpi"][i]),
        }
        diag_kmi.append(row)
        print(f"  mf={row['mq']:.3f}: Md/Fpi={row['Md_over_Fpi']:.3f}({int(round(row['eMd_over_Fpi']*1000))})  "
              f"MN/Fpi={row['MN_over_Fpi']:.2f}  Md/MN={row['Md_over_MN']:.3f}  "
              f"Md/Mpi={row['Md_over_Mpi']:.3f}  Mpi/Fpi={row['Mpi_over_Fpi']:.2f}")
    results["diagnostics_LATKMI"] = diag_kmi

    print("\n=================================================================")
    print("STEP 4: JOINT dEFT + BARYON FITS (LSD Nf=8)")
    print("=================================================================")
    # Main dataset: {Mpi, Fpi, Md, FS, MN} (25 pts) AND {Mpi, Fpi, Md, FS, a0, MN} (30 pts)
    lsd_fits = {}
    for name, kw in [
        ("VDelta_20_noFS", dict(use_FS=False, use_MN=True, use_a0=False)),
        ("VDelta_25_FS", dict(use_FS=True, use_MN=True, use_a0=False)),
        ("VDelta_30_FS_a0", dict(use_FS=True, use_MN=True, use_a0=True)),
        ("V4_20_noFS", dict(Delta_fixed=4.0, use_FS=False, use_MN=True, use_a0=False)),
        ("V4_25_FS", dict(Delta_fixed=4.0, use_FS=True, use_MN=True, use_a0=False)),
        ("V4_30_FS_a0", dict(Delta_fixed=4.0, use_FS=True, use_MN=True, use_a0=True)),
        ("VDelta_25_NLO_mpisq", dict(use_FS=True, use_MN=True, baryon_mode="NLO_mpisq")),
        ("VDelta_25_NLO_mq", dict(use_FS=True, use_MN=True, baryon_mode="NLO_mq")),
    ]:
        r = fit_Vdelta(LSD23, **kw, n_starts=16)
        lsd_fits[name] = r
        print(f"  {name:22s}: chi2/dof={r['chi2']:6.2f}/{r['dof']:2d}  AIC={r['aic']:5.1f}  "
              f"Delta={r['Delta']:.3f}  y={r['y']:.3f}  P={r['P']:.4f}  r1={r['r1']:.2f}  "
              f"mD/fpi={r['md_fpi']:.2f}  mD/MB={r['mD_over_MB']:.3f}  Gamma/mD={r['Gamma_over_md_tree']:.3f}")

    # Constrained m_D = 0 (CFT)
    lsd_md0 = fit_mD0_CFT(LSD23, use_FS=True, use_MN=True, use_a0=False)
    print(f"  {'mD=0_dEFT_25':22s}: chi2/dof={lsd_md0['dEFT_Achi4']['chi2']:6.2f}/{lsd_md0['dEFT_Achi4']['dof']:2d}  "
          f"AIC={lsd_md0['dEFT_Achi4']['aic']:5.1f}  y={lsd_md0['dEFT_Achi4']['y']:.3f}  "
          f"P={lsd_md0['dEFT_Achi4']['P']:.4f}  RS_pred={lsd_md0['dEFT_Achi4']['RS_pred']:.3f}")
    print(f"  {'generic_CFT_25':22s}: chi2/dof={lsd_md0['generic_CFT']['chi2']:6.2f}/{lsd_md0['generic_CFT']['dof']:2d}  "
          f"AIC={lsd_md0['generic_CFT']['aic']:5.1f}  gamma*={lsd_md0['generic_CFT']['gamma_star']:.3f}")
    lsd_md0_30 = fit_mD0_CFT(LSD23, use_FS=True, use_MN=True, use_a0=True)
    print(f"  {'mD=0_dEFT_30':22s}: chi2/dof={lsd_md0_30['dEFT_Achi4']['chi2']:6.2f}/{lsd_md0_30['dEFT_Achi4']['dof']:2d}  "
          f"AIC={lsd_md0_30['dEFT_Achi4']['aic']:5.1f}")
    print(f"  {'generic_CFT_30':22s}: chi2/dof={lsd_md0_30['generic_CFT']['chi2']:6.2f}/{lsd_md0_30['generic_CFT']['dof']:2d}  "
          f"AIC={lsd_md0_30['generic_CFT']['aic']:5.1f}")
    lsd_fits["mD0_25"] = lsd_md0
    lsd_fits["mD0_30"] = lsd_md0_30

    # Fixed-Delta profile likelihood (LSD 25 pts & 30 pts)
    print("\n  LSD Nf=8 fixed-Delta profile (25 pts: Mpi,Fpi,Md,FS,MN):")
    lsd_profile = []
    for D in [1.5, 2.0, 2.25, 2.5, 2.75, 3.0, 3.25, 3.5, 3.7, 3.85, 3.95, 3.99, 4.0]:
        r = fit_Vdelta(LSD23, Delta_fixed=D, use_FS=True, use_MN=True, n_starts=12)
        dchi2 = r["chi2"] - lsd_fits["VDelta_25_FS"]["chi2"]
        row = {"Delta": D, "chi2": r["chi2"], "dchi2": dchi2, "mD_over_MB": r["mD_over_MB"],
               "md_fpi": r["md_fpi"], "r1": r["r1"], "y": r["y"], "P": r["P"],
               "Gamma_over_md": r["Gamma_over_md_tree"]}
        lsd_profile.append(row)
        print(f"    Delta={D:4.2f}: chi2={r['chi2']:6.2f} (dchi2={dchi2:+5.2f})  "
              f"mD/MB={r['mD_over_MB']:.3f}  r1={r['r1']:.2f}  Gamma/mD={r['Gamma_over_md_tree']:.3f}")
    lsd_fits["profile_25"] = lsd_profile

    # Mass-range convergence (3, 4, 5 lightest ensembles)
    print("\n  LSD Nf=8 mass-range convergence (VDelta & V4, with FS+MN):")
    lsd_conv = []
    for n_ens in [3, 4, 5]:
        d_sub = slice_data(LSD23, slice(0, n_ens))
        rD = fit_Vdelta(d_sub, use_FS=True, use_MN=True, n_starts=12)
        r4 = fit_Vdelta(d_sub, Delta_fixed=4.0, use_FS=True, use_MN=True, n_starts=12)
        row = {"n_ens": n_ens, "mq_max": float(d_sub["mq"][-1]),
               "VDelta_chi2_dof": f"{rD['chi2']:.2f}/{rD['dof']}", "VDelta_Delta": rD["Delta"],
               "VDelta_mD_MB": rD["mD_over_MB"], "VDelta_r1": rD["r1"],
               "V4_chi2_dof": f"{r4['chi2']:.2f}/{r4['dof']}", "V4_mD_MB": r4["mD_over_MB"],
               "V4_r1": r4["r1"]}
        lsd_conv.append(row)
        print(f"    n_ens={n_ens} (mq<={row['mq_max']:.5f}): VDelta chi2/dof={row['VDelta_chi2_dof']} "
              f"Delta={row['VDelta_Delta']:.2f} mD/MB={row['VDelta_mD_MB']:.3f} r1={row['VDelta_r1']:.2f} | "
              f"V4 chi2/dof={row['V4_chi2_dof']} mD/MB={row['V4_mD_MB']:.3f} r1={row['V4_r1']:.2f}")
    lsd_fits["mass_convergence"] = lsd_conv

    # Extended 3-term potential sensitivity (at Delta=3.06)
    print("\n  LSD Nf=8 3-term potential V_3 sensitivity (Delta=3.06, 25 pts):")
    v3_rows = []
    for kap in [-0.2, -0.1, 0.0, 0.1, 0.25, 0.5, 1.0]:
        r = fit_V3(LSD23, Delta_fixed=3.06, c2_ratio=kap, use_FS=True, use_MN=True)
        if r is not None:
            v3_rows.append(r)
            print(f"    kappa={kap:+5.2f}: chi2/dof={r['chi2']:5.2f}/{r['dof']}  "
                  f"mD/MB={r['mD_over_MB']:.3f}  r1={r['r1']:.2f}  y={r['y']:.3f}")
    lsd_fits["V3_sensitivity"] = v3_rows
    results["LSD_Nf8_fits"] = lsd_fits

    print("\n=================================================================")
    print("STEP 5: JOINT dEFT + BARYON FITS (LatKMI Nf=8, 2016+2025)")
    print("=================================================================")
    kmi_fits = {}
    for label, n_ens, ek in [
        ("tot_n4", 4, "eMd_tot"), ("tot_n5", 5, "eMd_tot"),
        ("tot_n6", 6, "eMd_tot"), ("tot_n7", 7, "eMd_tot"),
        ("stat_n5", 5, "eMd_stat"), ("stat_n7", 7, "eMd_stat"),
        ("half_n5", 5, "eMd_half"),
    ]:
        d_sub = slice_data(LATKMI, slice(0, n_ens))
        rD = fit_Vdelta(d_sub, use_FS=False, use_MN=True, eMd_key=ek, n_starts=16)
        r4 = fit_Vdelta(d_sub, Delta_fixed=4.0, use_FS=False, use_MN=True, eMd_key=ek, n_starts=12)
        rm = fit_mD0_CFT(d_sub, use_FS=False, use_MN=True, eMd_key=ek)
        kmi_fits[label] = {"VDelta": rD, "V4": r4, "mD0": rm}
        print(f"  {label:8s} (mf<={d_sub['mq'][-1]:.3f}): "
              f"VDelta chi2/dof={rD['chi2']:5.2f}/{rD['dof']:2d} D={rD['Delta']:.2f} mD/MB={rD['mD_over_MB']:.3f} r1={rD['r1']:.2f} | "
              f"V4 chi2/dof={r4['chi2']:5.2f}/{r4['dof']:2d} mD/MB={r4['mD_over_MB']:.3f} r1={r4['r1']:.2f} | "
              f"CFT chi2/dof={rm['generic_CFT']['chi2']:5.2f}/{rm['generic_CFT']['dof']:2d} "
              f"Achi4={rm['dEFT_Achi4']['chi2']:5.2f}/{rm['dEFT_Achi4']['dof']:2d}")

    # Fixed-Delta profile for LatKMI (n=5, mf in [0.009, 0.03], eMd_tot)
    print("\n  LatKMI Nf=8 fixed-Delta profile (5 pts, mf<=0.03, eMd_tot):")
    d_k5 = slice_data(LATKMI, slice(0, 5))
    kmi_prof = []
    base_k5 = kmi_fits["tot_n5"]["VDelta"]["chi2"]
    for D in [1.5, 2.0, 2.5, 3.0, 3.25, 3.5, 3.7, 3.85, 3.95, 4.0]:
        r = fit_Vdelta(d_k5, Delta_fixed=D, use_FS=False, use_MN=True, eMd_key="eMd_tot", n_starts=12)
        dchi2 = r["chi2"] - base_k5
        kmi_prof.append({"Delta": D, "chi2": r["chi2"], "dchi2": dchi2, "mD_over_MB": r["mD_over_MB"],
                         "r1": r["r1"], "y": r["y"], "P": r["P"]})
        print(f"    Delta={D:4.2f}: chi2={r['chi2']:6.2f} (dchi2={dchi2:+5.2f})  "
              f"mD/MB={r['mD_over_MB']:.3f}  r1={r['r1']:.2f}  P={r['P']:.4f}")
    kmi_fits["profile_tot_n5"] = kmi_prof

    # Also test LatKMI with Matsuzaki-Yamawaki chiral-log formula Eq. (chirallog) of 2505.08658
    # AND linear M_sigma^2 = d0 + d1 M_pi^2 reproduction
    mpi2_5 = d_k5["Mpi"]**2
    msig2_5 = d_k5["Md"]**2
    emsig2_5 = 2.0 * d_k5["Md"] * d_k5["eMd_stat"]
    w5 = 1.0 / emsig2_5**2
    X5 = np.vstack([np.ones(5), mpi2_5]).T
    cov5 = np.linalg.inv(X5.T @ np.diag(w5) @ X5)
    b5 = cov5 @ X5.T @ np.diag(w5) @ msig2_5
    chi2_5 = float(np.sum(w5 * (msig2_5 - X5 @ b5)**2))
    print(f"\n  LatKMI 2505 M_sigma^2 = d0 + d1 M_pi^2 (mf<=0.03, stat): "
          f"d0={b5[0]:.4f}({math.sqrt(cov5[0,0]):.4f}) [pub -0.0066(62)], "
          f"d1={b5[1]:.2f}({math.sqrt(cov5[1,1]):.2f}) [pub 1.01(20)], chi2/dof={chi2_5:.2f}/3 [pub 0.21*3=0.63]")
    kmi_fits["linear_d0_d1_check"] = {
        "d0": float(b5[0]), "ed0": float(math.sqrt(cov5[0,0])),
        "d1": float(b5[1]), "ed1": float(math.sqrt(cov5[1,1])),
        "chi2": chi2_5, "dof": 3,
    }
    # Check Matsuzaki-Yamawaki chiral expansion parameter chi = 2 Nf (M_pi / (4 pi F_raw))^2
    F_kmi_chiral = 0.02120
    chi_kmi = 2.0 * 8.0 * (d_k5["Mpi"] / (4.0 * math.pi * F_kmi_chiral))**2
    print(f"  LatKMI chi = 2 Nf (M_pi / 4 pi F)^2 on mf=[0.009,0.03]: {np.round(chi_kmi, 2)} (>> 1, outside log regime!)")
    kmi_fits["chi_kmi_range"] = [float(chi_kmi[0]), float(chi_kmi[-1])]
    results["LatKMI_Nf8_fits"] = kmi_fits

    print("\n=================================================================")
    print("STEP 6: LSD Nf=4 BENCHMARK (beta_F=6.6, 3 mass points)")
    print("=================================================================")
    nf4_fits = {}
    for D in [2.0, 2.5, 3.0, 3.5, 4.0]:
        r = fit_Vdelta(LSD4, Delta_fixed=D, use_FS=False, use_MN=True, n_starts=12)
        nf4_fits[f"D_{D:.1f}"] = r
        print(f"  LSD Nf=4 Delta={D:.1f}: chi2/dof={r['chi2']:6.2f}/{r['dof']:2d}  "
              f"y={r['y']:.3f}  P={r['P']:.4f}  r1={r['r1']:.2f}  mD/MB={r['mD_over_MB']:.3f}  "
              f"Gamma/mD={r['Gamma_over_md_tree']:.3f}")
    r4_free = fit_Vdelta(LSD4, use_FS=False, use_MN=True, n_starts=16)
    r4_md0 = fit_mD0_CFT(LSD4, use_FS=False, use_MN=True)
    print(f"  LSD Nf=4 free D  : chi2/dof={r4_free['chi2']:6.2f}/{r4_free['dof']:2d}  "
          f"D={r4_free['Delta']:.2f}  y={r4_free['y']:.3f}  P={r4_free['P']:.4f}  r1={r4_free['r1']:.2f}  mD/MB={r4_free['mD_over_MB']:.3f}")
    print(f"  LSD Nf=4 mD=0    : dEFT_Achi4 chi2/dof={r4_md0['dEFT_Achi4']['chi2']:6.2f}/{r4_md0['dEFT_Achi4']['dof']:2d}  "
          f"generic_CFT chi2/dof={r4_md0['generic_CFT']['chi2']:6.2f}/{r4_md0['generic_CFT']['dof']:2d}")
    nf4_fits["free"] = r4_free
    nf4_fits["mD0"] = r4_md0
    # Also LatKMI Nf=4 (no M_N, 3 pts: Mpi, Fpi, Md -> 9 pts)
    r4k_free = fit_Vdelta(KMI4, use_FS=False, use_MN=False, n_starts=12)
    r4k_v4 = fit_Vdelta(KMI4, Delta_fixed=4.0, use_FS=False, use_MN=False, n_starts=12)
    r4k_md0 = fit_mD0_CFT(KMI4, use_FS=False, use_MN=False)
    print(f"  KMI Nf=4 free D  : chi2/dof={r4k_free['chi2']:6.2f}/{r4k_free['dof']:2d}  "
          f"D={r4k_free['Delta']:.2f}  mD/fpi={r4k_free['md_fpi']:.2f}  r1={r4k_free['r1']:.2f}")
    print(f"  KMI Nf=4 V4      : chi2/dof={r4k_v4['chi2']:6.2f}/{r4k_v4['dof']:2d}  "
          f"mD/fpi={r4k_v4['md_fpi']:.2f}  r1={r4k_v4['r1']:.2f}")
    print(f"  KMI Nf=4 CFT     : chi2/dof={r4k_md0['generic_CFT']['chi2']:6.2f}/{r4k_md0['generic_CFT']['dof']:2d}")
    nf4_fits["KMI4_free"] = r4k_free
    nf4_fits["KMI4_V4"] = r4k_v4
    nf4_fits["KMI4_mD0"] = r4k_md0
    results["Nf4_fits"] = nf4_fits

    print("\n=================================================================")
    print("STEP 7: PARAMETRIC BOOTSTRAP & MC CONVERGENCE CHECK")
    print("=================================================================")
    boot_lsd_VD = run_bootstrap(LSD23, Delta_fixed=None, use_FS=True, use_MN=True, n_boot=600, seed=2026)
    boot_lsd_V4 = run_bootstrap(LSD23, Delta_fixed=4.0, use_FS=True, use_MN=True, n_boot=600, seed=2027)
    boot_kmi_V4 = run_bootstrap(d_k5, Delta_fixed=4.0, use_FS=False, use_MN=True, eMd_key="eMd_tot", n_boot=600, seed=2028)
    boot_kmi_VD = run_bootstrap(d_k5, Delta_fixed=None, use_FS=False, use_MN=True, eMd_key="eMd_tot", n_boot=600, seed=2029)
    # Check convergence of LSD V_Delta bootstrap across N = 100, 200, 400, 600
    raw = np.array(boot_lsd_VD["_raw_mD_MB"])
    conv_mc = []
    for nn in [100, 200, 400, len(raw)]:
        sub = raw[:nn]
        conv_mc.append({
            "N": int(nn), "median": float(np.median(sub)),
            "p16": float(np.percentile(sub, 15.865)),
            "p84": float(np.percentile(sub, 84.135)),
        })
    print("  MC convergence (LSD 25pt V_Delta mD/MB):")
    for c in conv_mc:
        print(f"    N={c['N']:3d}: {c['median']:.3f} [{c['p16']:.3f}, {c['p84']:.3f}]")
    for name, b in [("LSD V_Delta (25pt)", boot_lsd_VD), ("LSD V_4 (25pt)", boot_lsd_V4),
                    ("KMI V_Delta (n=5)", boot_kmi_VD), ("KMI V_4 (n=5)", boot_kmi_V4)]:
        s = b["mD_over_MB"]
        d = b["Delta"]
        g = b["Gamma_over_md"]
        r = b["r1"]
        print(f"  {name:20s} (fail={b['n_fail']}/{b['n_boot']}): "
              f"mD/MB={s['median']:.3f} [{s['p16']:.3f}, {s['p84']:.3f}] (95%: [{s['p2.5']:.3f}, {s['p97.5']:.3f}])  "
              f"Delta={d['median']:.2f} [{d['p16']:.2f}, {d['p84']:.2f}]  "
              f"r1={r['median']:.2f} [{r['p16']:.2f}, {r['p84']:.2f}]  "
              f"Gamma/mD={g['median']:.2f} [{g['p16']:.2f}, {g['p84']:.2f}]")
    for b in (boot_lsd_VD, boot_lsd_V4, boot_kmi_VD, boot_kmi_V4):
        b.pop("_raw_mD_MB", None)
    results["bootstrap"] = {
        "LSD_VDelta_25": boot_lsd_VD, "LSD_V4_25": boot_lsd_V4,
        "KMI_VDelta_n5": boot_kmi_VD, "KMI_V4_n5": boot_kmi_V4,
        "MC_convergence_LSD_VDelta": conv_mc,
    }

    print("\n=================================================================")
    print("STEP 8: CHIRAL-LIMIT (M_pi=0) D->pi pi WIDTH & UNITARIZED POLE")
    print("=================================================================")
    # Representative scenarios:
    #   QCD Nf=2 reference: f_pi = 86 MeV (chiral), f_d = 93 MeV (Zwicky eq. Fsig), m_d = 500 MeV, M_B = 880 MeV
    #   Nf=4 LSD (V_4): from nf4_fits["D_4.0"]
    #   Nf=8 LSD V_Delta (25pt), V_4 (25pt), Delta=3.5, Delta=3.9
    #   Nf=8 KMI V_4 (n=5), V_Delta (n=5)
    #   Nf=8 GS 2020 (2003.00114): md/fpi = sqrt(3.03) = 1.741, fd/fpi = 3.427, MB/fpi = 10.9
    scenarios = [
        ("QCD_Nf2_ref", 2, 1.0, 93.0/86.0, 500.0/86.0, 880.0/86.0),
        ("Nf4_LSD_V4", 4, 1.0, 1.0/math.sqrt(nf4_fits["D_4.0"]["P"]),
         nf4_fits["D_4.0"]["md_fpi"], nf4_fits["D_4.0"]["MB_fpi"]),
        ("Nf8_LSD_VDelta_25", 8, 1.0, 1.0/math.sqrt(lsd_fits["VDelta_25_FS"]["P"]),
         lsd_fits["VDelta_25_FS"]["md_fpi"], lsd_fits["VDelta_25_FS"]["MB_fpi"]),
        ("Nf8_LSD_V4_25", 8, 1.0, 1.0/math.sqrt(lsd_fits["V4_25_FS"]["P"]),
         lsd_fits["V4_25_FS"]["md_fpi"], lsd_fits["V4_25_FS"]["MB_fpi"]),
        ("Nf8_LSD_GS2020", 8, 1.0, 3.427, math.sqrt(3.03), 10.9),
        ("Nf8_KMI_V4_n5", 8, 1.0, 1.0/math.sqrt(kmi_fits["tot_n5"]["V4"]["P"]),
         kmi_fits["tot_n5"]["V4"]["md_fpi"], kmi_fits["tot_n5"]["V4"]["MB_fpi"]),
        ("Nf8_KMI_VDelta_n5", 8, 1.0, 1.0/math.sqrt(kmi_fits["tot_n5"]["VDelta"]["P"]),
         kmi_fits["tot_n5"]["VDelta"]["md_fpi"], kmi_fits["tot_n5"]["VDelta"]["MB_fpi"]),
        ("Nf8_KMI_VDelta_n4", 8, 1.0, 1.0/math.sqrt(kmi_fits["tot_n4"]["VDelta"]["P"]),
         kmi_fits["tot_n4"]["VDelta"]["md_fpi"], kmi_fits["tot_n4"]["VDelta"]["MB_fpi"]),
        ("Nf8_KMI_V4_n4", 8, 1.0, 1.0/math.sqrt(kmi_fits["tot_n4"]["V4"]["P"]),
         kmi_fits["tot_n4"]["V4"]["md_fpi"], kmi_fits["tot_n4"]["V4"]["MB_fpi"]),
        ("Nf8_pure_Weinberg", 8, 1.0, 3.13, 1e4, 10.9),
    ]
    pole_results = {}
    for name, Nf, fpi, fd, md, MB in scenarios:
        g_tree = (Nf**2 - 1) / (32.0 * math.pi) * (md / fd)**2 if md < 1e3 else float("inf")
        km_all = find_all_kmatrix_poles(Nf, fpi, fd, md, include_tu=True)
        km_full = km_all[0] if km_all else None
        km_s = find_kmatrix_pole(Nf, fpi, fd, md, include_tu=False)
        b_scan = {}
        if md < 1e3:
            for mu_name, mu_val in [("mu_md", md), ("mu_fd", fd), ("mu_MB", MB),
                                    ("mu_LamChi", 4.0 * math.pi * fpi / math.sqrt(Nf))]:
                b_scan[mu_name] = find_bubble_pole(Nf, fpi, fd, md, mu_val)
        pole_results[name] = {
            "Nf": Nf, "fd_fpi": float(fd), "md_fpi": float(md), "MB_fpi": float(MB),
            "mD_tree_over_MB": float(md / MB) if md < 1e3 else None,
            "Gamma_tree_over_md": float(g_tree) if md < 1e3 else None,
            "Kmat_all": km_all,
            "Kmat_full": km_full, "Kmat_s_only": km_s,
            "Kmat_mpole_over_MB": float(km_full["m_pole"] / MB) if km_full else None,
            "Bubble_scan": b_scan,
        }
        kp_str = "; ".join(
            f"{p['m_pole']/MB:.3f}-{(0.5*p['Gamma_pole'])/MB:.3f}i(G/m={p['Gamma_over_mpole']:.2f})"
            for p in km_all
        )
        b_str = ""
        if "mu_MB" in b_scan and b_scan["mu_MB"]["c0"]:
            bm = b_scan["mu_MB"]["c0"]
            b_str = f"  Bub(MB,c0): mP/MB={bm['m_pole']/MB:.3f} G/m={bm['Gamma_over_mpole']:.2f}"
        print(f"  {name:20s}: mD_tree/MB={md/MB if md<1e3 else float('nan'):.3f}  "
              f"G_tree/mD={g_tree if md<1e3 else float('nan'):.3f}  "
              f"Kmat_all: [{kp_str}]{b_str}")
    results["chiral_limit_poles"] = pole_results

    # Also compute threshold crossing mass M_D(m) = 2 M_pi(m) for LSD V_Delta & V_4
    print("\n  Threshold crossing M_D(m) = 2 M_pi(m) for LSD Nf=8:")
    thresh = {}
    for name in ("VDelta_25_FS", "V4_25_FS"):
        rfit = lsd_fits[name]
        def diff_thr(logm):
            m = math.exp(logm)
            pr = predict_Vdelta(np.array([m]), rfit["theta"][:6] if name == "VDelta_25_FS"
                                else rfit["theta"][:5] + [4.0], 8)
            return float(pr["Md"][0] / pr["Mpi"][0] - 2.0)
        m_thr = math.exp(optimize.brentq(diff_thr, math.log(1e-8), math.log(1.25e-3)))
        pr_thr = predict_Vdelta(np.array([m_thr]), rfit["theta"][:6] if name == "VDelta_25_FS"
                                else rfit["theta"][:5] + [4.0], 8)
        thresh[name] = {
            "am_thr": float(m_thr), "ratio_to_lightest": float(m_thr / 0.00125),
            "Mpi_over_Fpi_thr": float(pr_thr["Mpi"][0] / pr_thr["Fpi"][0]),
            "r_thr": float(pr_thr["r"][0]),
        }
        print(f"    {name:16s}: am_thr={m_thr:.3e} ({m_thr/0.00125:.2f} x 0.00125), "
              f"Mpi/Fpi={thresh[name]['Mpi_over_Fpi_thr']:.2f}, r={thresh[name]['r_thr']:.2f}")
    results["threshold_crossing_LSD"] = thresh

    # Large-Nf scaling curve of K-matrix pole m_pole / M_B vs (m_d/M_B) for Nf=2,4,6,8,10
    # assuming fixed f_d / f_pi = sqrt(2/Nf)*(3-gamma_m) vs f_d/f_pi = sqrt(Nf/2) (unitary) vs fixed N_f P = 0.82
    print("\n  K-matrix pole ratio m_pole/M_B across Nf (fixed N_f*P = 0.82, M_B/f_pi = 10.9):")
    nf_curve = []
    for Nf in [2, 4, 6, 8, 10, 12]:
        fd = math.sqrt(Nf / 0.82)
        MB = 10.9
        row = {"Nf": Nf, "fd_fpi": float(fd), "entries": []}
        for md_MB in [0.05, 0.15, 0.25, 0.40]:
            md = md_MB * MB
            km = find_kmatrix_pole(Nf, 1.0, fd, md, include_tu=True)
            g_t = (Nf**2 - 1) / (32.0 * math.pi) * (md / fd)**2
            row["entries"].append({
                "md_tree_MB": md_MB, "Gamma_tree_md": float(g_t),
                "mP_MB": float(km["m_pole"] / MB) if km else None,
                "GammaP_mP": float(km["Gamma_over_mpole"]) if km else None,
            })
        nf_curve.append(row)
        s_line = "  ".join(
            f"{e['md_tree_MB']:.2f}->mP={e['mP_MB']:.3f}(G/m={e['GammaP_mP']:.2f},Gt={e['Gamma_tree_md']:.2f})"
            for e in row["entries"]
        )
        print(f"    Nf={Nf:2d} (fd/fpi={fd:.2f}): {s_line}")
    results["large_Nf_pole_curve"] = nf_curve

    # Cross-check: also run unconstrained AIP Eqs. (1)-(3) WITH M_N on LSD 25 pts & LatKMI 5 pts
    print("\n=================================================================")
    print("STEP 9: UNCONSTRAINED AIP EQS.(1)-(3) WITH M_N & F_S")
    print("=================================================================")
    aip_lsd_25 = fit_AIP_eqs123(LSD23, use_FS=True, use_MN=True)
    aip_kmi_20 = fit_AIP_eqs123(d_k5, use_FS=False, use_MN=True, eMd_key="eMd_tot")
    print(f"  LSD23 25pt (+FS+MN): chi2/dof={aip_lsd_25['chi2']:.2f}/{aip_lsd_25['dof']}  "
          f"Delta={aip_lsd_25['Delta']:.3f}  y={aip_lsd_25['y']:.3f}  P={aip_lsd_25['P']:.4f}  "
          f"A={aip_lsd_25['A']:.3f}  B={aip_lsd_25['B']:.4f}  phase={aip_lsd_25['phase_favored']}  "
          f"mD/MB={aip_lsd_25['mD_over_MB']:.3f}")
    print(f"  KMI 5pt (+MN,tot)  : chi2/dof={aip_kmi_20['chi2']:.2f}/{aip_kmi_20['dof']}  "
          f"Delta={aip_kmi_20['Delta']:.3f}  y={aip_kmi_20['y']:.3f}  P={aip_kmi_20['P']:.4f}  "
          f"A={aip_kmi_20['A']:.3f}  B={aip_kmi_20['B']:.4f}  phase={aip_kmi_20['phase_favored']}  "
          f"mD/MB={aip_kmi_20['mD_over_MB']:.3f}")
    results["AIP_unconstrained_with_MN"] = {"LSD23_25": aip_lsd_25, "KMI_5": aip_kmi_20}

    # Save JSON
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved all results to {out_path}")


if __name__ == "__main__":
    main()
