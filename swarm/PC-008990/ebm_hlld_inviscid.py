"""Conservative shock-capturing finite-volume (MUSCL-MC + HLLD/HLL + SSP-RK2)
1D compressible ideal (nu = 0) MHD Expanding-Box Model (Grappin & Velli 1996).

Purpose:
  Provides an independent zero-explicit-diffusivity (nu = 0, no linear k = 1 pump
  damping) cross-check of the finite-diffusivity pseudospectral EBM runs in
  ebm_pdi_mhd.py, testing:
    1. Derby (1978) Eq. (17) linear PDI growth rates.
    2. Exact undamped WKB recovery (f_work -> 1) with zero noise.
    3. Grid (N = 256 -> 512 -> 1024 -> 2048) and Riemann-solver (HLLD vs HLL,
       MC vs Minmod) convergence of the nu = 0 1D PDI partition.
    4. Exact expanding-box isentropic heating diagnostic Q_irrev based on the
       adiabatic invariant Z(t) = V(t) * <p^(1/gamma)>, verified on a smooth
       reversible sound wave.
    5. Parameter sweeps (tau_exp, initial noise seed, integration time t_end,
       beta_p, eta_0, polarization, cross-helicity) separating genuine ideal 1D
       PDI behavior from finite-nu damping artifacts.
"""

from __future__ import annotations

import json
import math
import os
import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import ebm_pdi_mhd as ebm

GAMMA = 5.0 / 3.0


def limiter_slope(q: np.ndarray, kind: str = "mc") -> np.ndarray:
    dq_l = q - np.roll(q, 1, axis=-1)
    dq_r = np.roll(q, -1, axis=-1) - q
    same = (dq_l * dq_r) > 0.0
    if kind == "minmod":
        return np.where(same, np.sign(dq_l) * np.minimum(np.abs(dq_l), np.abs(dq_r)), 0.0)
    dq_c = 0.5 * (dq_l + dq_r)
    return np.where(
        same,
        np.sign(dq_c) * np.minimum(np.abs(dq_c), 2.0 * np.minimum(np.abs(dq_l), np.abs(dq_r))),
        0.0,
    )


def cons_to_prim(U: np.ndarray):
    rho = U[0]
    ir = 1.0 / rho
    vx, vy, vz = U[1] * ir, U[2] * ir, U[3] * ir
    By, Bz = U[4], U[5]
    p = np.maximum(
        (GAMMA - 1.0) * (U[6] - 0.5 * rho * (vx * vx + vy * vy + vz * vz) - 0.5 * (By * By + Bz * Bz)),
        1e-12,
    )
    return rho, vx, vy, vz, By, Bz, p


def prim_to_cons(rho, vx, vy, vz, By, Bz, p) -> np.ndarray:
    U = np.empty((7, rho.size), dtype=np.float64)
    U[0] = rho
    U[1] = rho * vx
    U[2] = rho * vy
    U[3] = rho * vz
    U[4] = By
    U[5] = Bz
    U[6] = p / (GAMMA - 1.0) + 0.5 * rho * (vx * vx + vy * vy + vz * vz) + 0.5 * (By * By + Bz * Bz)
    return U


def flux_and_cf(rho, vx, vy, vz, By, Bz, p, Bx: float):
    ir = 1.0 / rho
    b2 = By * By + Bz * Bz
    pt = p + 0.5 * b2
    Et = p / (GAMMA - 1.0) + 0.5 * rho * (vx * vx + vy * vy + vz * vz) + 0.5 * b2
    F = np.empty((7, rho.size), dtype=np.float64)
    F[0] = rho * vx
    F[1] = rho * vx * vx + pt
    F[2] = rho * vx * vy - Bx * By
    F[3] = rho * vx * vz - Bx * Bz
    F[4] = vx * By - Bx * vy
    F[5] = vx * Bz - Bx * vz
    F[6] = (Et + pt) * vx - Bx * (By * vy + Bz * vz)
    cs2 = GAMMA * p * ir
    va2 = (Bx * Bx + b2) * ir
    vax2 = (Bx * Bx) * ir
    disc = np.maximum((cs2 + va2) ** 2 - 4.0 * cs2 * vax2, 0.0)
    cf = np.sqrt(0.5 * (cs2 + va2 + np.sqrt(disc)))
    return F, cf


def hlld_flux(PL: np.ndarray, PR: np.ndarray, Bx: float):
    """Miyoshi & Kusano (2005) HLLD Riemann solver for 1D ideal MHD (E_tot omits constant Bx^2/2)."""
    rL, uL, vL, wL, ByL, BzL, pL = PL
    rR, uR, vR, wR, ByR, BzR, pR = PR
    UL = prim_to_cons(rL, uL, vL, wL, ByL, BzL, pL)
    UR = prim_to_cons(rR, uR, vR, wR, ByR, BzR, pR)
    FL, cfL = flux_and_cf(rL, uL, vL, wL, ByL, BzL, pL, Bx)
    FR, cfR = flux_and_cf(rR, uR, vR, wR, ByR, BzR, pR, Bx)

    SL = np.minimum(uL, uR) - np.maximum(cfL, cfR)
    SR = np.maximum(uL, uR) + np.maximum(cfL, cfR)
    ptL = pL + 0.5 * (ByL * ByL + BzL * BzL)
    ptR = pR + 0.5 * (ByR * ByR + BzR * BzR)

    den = (SR - uR) * rR - (SL - uL) * rL
    den = np.where(np.abs(den) > 1e-15, den, 1e-15)
    SM = ((SR - uR) * rR * uR - (SL - uL) * rL * uL - ptR + ptL) / den
    ptS = ((SR - uR) * rR * ptL - (SL - uL) * rL * ptR + rL * rR * (SR - uR) * (SL - uL) * (uR - uL)) / den

    dSL = np.where(np.abs(SL - SM) > 1e-15, SL - SM, 1e-15)
    dSR = np.where(np.abs(SR - SM) > 1e-15, SR - SM, 1e-15)
    rSL = np.maximum(rL * (SL - uL) / dSL, 1e-12)
    rSR = np.maximum(rR * (SR - uR) / dSR, 1e-12)

    dL = rL * (SL - uL) * (SL - SM) - Bx * Bx
    dR = rR * (SR - uR) * (SR - SM) - Bx * Bx
    sL_sm = np.abs(dL) < 1e-12 * np.maximum(ptL, 1.0)
    sR_sm = np.abs(dR) < 1e-12 * np.maximum(ptR, 1.0)
    dLs = np.where(sL_sm, 1.0, dL)
    dRs = np.where(sR_sm, 1.0, dR)

    vSL = np.where(sL_sm, vL, vL - Bx * ByL * (SM - uL) / dLs)
    wSL = np.where(sL_sm, wL, wL - Bx * BzL * (SM - uL) / dLs)
    BySL = np.where(sL_sm, ByL, ByL * (rL * (SL - uL) ** 2 - Bx * Bx) / dLs)
    BzSL = np.where(sL_sm, BzL, BzL * (rL * (SL - uL) ** 2 - Bx * Bx) / dLs)

    vSR = np.where(sR_sm, vR, vR - Bx * ByR * (SM - uR) / dRs)
    wSR = np.where(sR_sm, wR, wR - Bx * BzR * (SM - uR) / dRs)
    BySR = np.where(sR_sm, ByR, ByR * (rR * (SR - uR) ** 2 - Bx * Bx) / dRs)
    BzSR = np.where(sR_sm, BzR, BzR * (rR * (SR - uR) ** 2 - Bx * Bx) / dRs)

    eSL = ((SL - uL) * UL[6] - ptL * uL + ptS * SM + Bx * ((vL * ByL + wL * BzL) - (vSL * BySL + wSL * BzSL))) / dSL
    eSR = ((SR - uR) * UR[6] - ptR * uR + ptS * SM + Bx * ((vR * ByR + wR * BzR) - (vSR * BySR + wSR * BzSR))) / dSR

    USL = np.array([rSL, rSL * SM, rSL * vSL, rSL * wSL, BySL, BzSL, eSL])
    USR = np.array([rSR, rSR * SM, rSR * vSR, rSR * wSR, BySR, BzSR, eSR])

    sqL, sqR = np.sqrt(rSL), np.sqrt(rSR)
    S_starL, S_starR = SM - abs(Bx) / sqL, SM + abs(Bx) / sqR
    sgnB = 1.0 if Bx >= 0.0 else -1.0
    inv_sq = 1.0 / (sqL + sqR)

    vSS = (sqL * vSL + sqR * vSR + (BySR - BySL) * sgnB) * inv_sq
    wSS = (sqL * wSL + sqR * wSR + (BzSR - BzSL) * sgnB) * inv_sq
    BySS = (sqL * BySR + sqR * BySL + sqL * sqR * (vSR - vSL) * sgnB) * inv_sq
    BzSS = (sqL * BzSR + sqR * BzSL + sqL * sqR * (wSR - wSL) * sgnB) * inv_sq

    vbSL, vbSR, vbSS = vSL * BySL + wSL * BzSL, vSR * BySR + wSR * BzSR, vSS * BySS + wSS * BzSS
    USSL = np.array([rSL, rSL * SM, rSL * vSS, rSL * wSS, BySS, BzSS, eSL - sqL * (vbSL - vbSS) * sgnB])
    USSR = np.array([rSR, rSR * SM, rSR * vSS, rSR * wSS, BySS, BzSS, eSR + sqR * (vbSR - vbSS) * sgnB])

    FSL = FL + SL * (USL - UL)
    FSR = FR + SR * (USR - UR)
    FSSL = FSL + S_starL * (USSL - USL)
    FSSR = FSR + S_starR * (USSR - USR)

    F = np.where(
        SL >= 0.0, FL,
        np.where(
            S_starL >= 0.0, FSL,
            np.where(
                SM >= 0.0, FSSL,
                np.where(
                    S_starR >= 0.0, FSSR,
                    np.where(SR >= 0.0, FSR, FR),
                ),
            ),
        ),
    )
    return F, np.maximum(cfL, cfR)


def run_fv_ebm(
    *,
    N: int = 512,
    M: int = 4,
    eta0: float = 0.60,
    beta_p: float = 0.20,
    tau_exp: float | None = 80.0,
    t_end: float = 120.0,
    noise_amp: float = 5e-3,
    seed: int = 42,
    cfl: float = 0.45,
    solver: str = "hlld",
    limiter: str = "mc",
    polarization: str = "circular",
    cross_helicity_in: float = 0.0,
    single_k: float | None = None,
    sound_wave_test: bool = False,
) -> dict:
    """Run conservative shock-capturing 1D EBM MHD with zero explicit viscosity/resistivity."""
    t0 = time.time()
    L = 2.0 * math.pi * M
    dx = L / N
    x = (np.arange(N) + 0.5) * dx
    rng = np.random.default_rng(seed)

    p0_val = 0.5 * beta_p
    if sound_wave_test:
        # Smooth reversible expanding acoustic wave (no transverse wave, no shock):
        # verifies Q_irrev_exact ~ 0!
        cs0 = math.sqrt(GAMMA * p0_val)
        amp = 0.02
        rho = 1.0 + amp * np.cos(x)
        vx = cs0 * amp * np.cos(x)
        p = p0_val * (rho ** GAMMA)
        By = np.zeros(N)
        Bz = np.zeros(N)
        vy = np.zeros(N)
        vz = np.zeros(N)
    else:
        rho = np.ones(N)
        if single_k is not None:
            rho += noise_amp * np.cos(single_k * x)
        elif noise_amp > 0.0:
            n_modes = min(int(2.5 * M), N // 6)
            for m in range(1, n_modes + 1):
                km = m / M
                ph = float(rng.uniform(0.0, 2.0 * math.pi))
                rho += (noise_amp / math.sqrt(n_modes)) * np.cos(km * x + ph)
            rho = np.maximum(rho, 0.2)
        vx = np.zeros(N)
        if polarization == "circular":
            by_o, bz_o = eta0 * np.cos(x), eta0 * np.sin(x)
        elif polarization == "linear":
            by_o, bz_o = math.sqrt(2.0) * eta0 * np.cos(x), np.zeros(N)
        elif polarization == "arc_sb":
            ph_a = 1.6 * np.sin(x)
            by_o, bz_o = eta0 * np.cos(ph_a), eta0 * np.sin(ph_a)
        else:
            raise ValueError(polarization)
        if cross_helicity_in > 0.0:
            nrm = 1.0 / math.sqrt(1.0 + cross_helicity_in * cross_helicity_in)
            ai = cross_helicity_in * nrm * eta0
            by_o, bz_o = by_o * nrm, bz_o * nrm
            by_i, bz_i = ai * np.cos(x + 1.1), -ai * np.sin(x + 1.1)
            By, Bz = by_o + by_i, bz_o + bz_i
            vy, vz = -by_o + by_i, -bz_o + bz_i
        else:
            By, Bz = by_o.copy(), bz_o.copy()
            vy, vz = -by_o.copy(), -bz_o.copy()
        p = np.full(N, p0_val)

    U = prim_to_cons(rho, vx, vy, vz, By, Bz, p)

    def _hVBx(t: float):
        if tau_exp is None:
            return 1.0, 0.0, 1.0, 1.0
        a = 1.0 + t / tau_exp
        return a, 1.0 / (tau_exp * a), a * a, 1.0 / (a * a)

    def _rhs(t: float, U_: np.ndarray):
        a, h, V, Bx = _hVBx(t)
        rho_, vx_, vy_, vz_, By_, Bz_, p_ = cons_to_prim(U_)
        P = np.vstack([rho_, vx_, vy_, vz_, By_, Bz_, p_])
        dP = limiter_slope(P, limiter)
        PL = P + 0.5 * dP
        PR = np.roll(P - 0.5 * dP, -1, axis=-1)
        PL[0] = np.maximum(PL[0], 1e-8 / (a * a))
        PR[0] = np.maximum(PR[0], 1e-8 / (a * a))
        PL[6] = np.maximum(PL[6], 1e-12 / (a ** (2.0 * GAMMA)))
        PR[6] = np.maximum(PR[6], 1e-12 / (a ** (2.0 * GAMMA)))

        if solver == "hlld":
            F_int, cf_m = hlld_flux(PL, PR, Bx)
        elif solver == "hll":
            UL, UR = prim_to_cons(*PL), prim_to_cons(*PR)
            FL, cfL = flux_and_cf(*PL, Bx)
            FR, cfR = flux_and_cf(*PR, Bx)
            sL = np.minimum(PL[1] - cfL, PR[1] - cfR)
            sR = np.maximum(PL[1] + cfL, PR[1] + cfR)
            F_int = np.where(
                sL >= 0.0, FL,
                np.where(sR <= 0.0, FR, (sR * FL - sL * FR + sL * sR * (UR - UL)) / np.maximum(sR - sL, 1e-15)),
            )
            cf_m = np.maximum(cfL, cfR)
        else:
            raise ValueError(solver)

        divF = (F_int - np.roll(F_int, 1, axis=-1)) / dx
        eth_ = p_ / (GAMMA - 1.0)
        eth_iso_ = (float(np.mean(p_ ** (1.0 / GAMMA))) ** GAMMA) / (GAMMA - 1.0)

        S = np.zeros_like(U_)
        S[0] = -2.0 * h * U_[0]
        S[1] = -2.0 * h * U_[1]
        S[2] = -3.0 * h * U_[2]
        S[3] = -3.0 * h * U_[3]
        S[4] = -h * U_[4]
        S[5] = -h * U_[5]
        S[6] = -2.0 * h * U_[6] - h * rho_ * (vy_ * vy_ + vz_ * vz_) - 2.0 * (GAMMA - 1.0) * h * eth_

        b2h = 0.5 * (By_ * By_ + Bz_ * Bz_)
        db2h_dx = (np.roll(b2h, -1) - np.roll(b2h, 1)) / (2.0 * dx)
        # Accumulators: [W_exp_perp, W_exp_th, W_exp_th_iso, W_wp_to_x]
        dacc = np.array([
            V * h * float(np.mean(rho_ * (vy_ * vy_ + vz_ * vz_))),
            V * 2.0 * (GAMMA - 1.0) * h * float(np.mean(eth_)),
            V * 2.0 * (GAMMA - 1.0) * h * eth_iso_,
            V * float(np.mean(-vx_ * db2h_dx)),
        ])
        vmax = float(np.max(np.abs(vx_) + cf_m))
        return -divF + S, dacc, vmax

    rho0, vx0, vy0, vz0, By0, Bz0, p0 = cons_to_prim(U)
    Ew0 = 0.5 * float(np.mean(rho0 * (vy0 ** 2 + vz0 ** 2) + By0 ** 2 + Bz0 ** 2))
    Etot0 = float(np.mean(U[6]))
    Eth0 = float(np.mean(p0)) / (GAMMA - 1.0)
    Eth_iso0 = (float(np.mean(p0 ** (1.0 / GAMMA))) ** GAMMA) / (GAMMA - 1.0)

    acc = np.zeros(4, dtype=np.float64)
    t = 0.0
    n_steps = 0
    pk_rrms = 0.0
    pk_dbm = 0.0
    max_etot_err = 0.0
    ht, hr = [0.0], [float(np.std(rho0) / np.mean(rho0))]
    next_d = t_end / 120.0

    while t < t_end - 1e-12:
        k1, da1, vmax = _rhs(t, U)
        dt = min(cfl * dx / max(vmax, 1e-6), t_end - t)
        U1 = U + dt * k1
        k2, da2, _ = _rhs(t + dt, U1)
        U = 0.5 * (U + U1 + dt * k2)
        acc += 0.5 * dt * (da1 + da2)
        t += dt
        n_steps += 1
        if t >= next_d - 1e-12 or t >= t_end - 1e-12:
            a, _, V, Bx = _hVBx(t)
            rho_, _, _, _, By_, Bz_, _ = cons_to_prim(U)
            rr = float(np.std(rho_) / np.mean(rho_))
            Bm = np.sqrt(Bx * Bx + By_ * By_ + Bz_ * Bz_)
            dbm = float(np.std(Bm) / np.mean(Bm))
            pk_rrms = max(pk_rrms, rr)
            pk_dbm = max(pk_dbm, dbm)
            ht.append(float(t))
            hr.append(rr)
            max_etot_err = max(max_etot_err, abs((V * float(np.mean(U[6])) + acc[0] + acc[1]) - Etot0) / Etot0)
            next_d += t_end / 120.0

    a, _, V, Bx = _hVBx(t)
    rho_, vx_, vy_, vz_, By_, Bz_, p_ = cons_to_prim(U)
    Ew_f = 0.5 * float(np.mean(rho_ * (vy_ ** 2 + vz_ ** 2) + By_ ** 2 + Bz_ ** 2))
    Ekx_f = 0.5 * float(np.mean(rho_ * vx_ ** 2))
    Eth_f = float(np.mean(p_)) / (GAMMA - 1.0)
    Eth_iso_f = (float(np.mean(p_ ** (1.0 / GAMMA))) ** GAMMA) / (GAMMA - 1.0)
    Q_tot_th = V * Eth_f - Eth0 + acc[1]
    Q_irrev = V * Eth_iso_f - Eth_iso0 + acc[2]
    dEw = Ew0 - V * Ew_f

    va_y, va_z = By_ / np.sqrt(rho_), Bz_ / np.sqrt(rho_)
    sc = -2.0 * float(np.mean(vy_ * va_y + vz_ * va_z)) / max(
        float(np.mean(vy_ ** 2 + vz_ ** 2 + va_y ** 2 + va_z ** 2)), 1e-30
    )
    ht_a, hr_a = np.array(ht), np.array(hr)
    m_fit = (hr_a >= 2e-3) & (hr_a <= 2e-2) if single_k is not None else (hr_a >= 2e-4) & (hr_a <= 2e-2)
    g_fit = float(np.polyfit(ht_a[m_fit], np.log(hr_a[m_fit]), 1)[0]) if np.sum(m_fit) >= 5 else float("nan")

    out = {
        "params": {
            "N": N, "M": M, "eta0": eta0, "beta_p": beta_p, "tau_exp": tau_exp,
            "t_end": t_end, "noise_amp": noise_amp, "seed": seed,
            "solver": solver, "limiter": limiter, "polarization": polarization,
            "cross_helicity_in": cross_helicity_in, "single_k": single_k,
        },
        "elapsed_s": float(time.time() - t0),
        "n_steps": n_steps,
        "a_final": float(a),
        "max_E_tot_err_rel": float(max_etot_err),
        "peak_rho_rms": float(pk_rrms),
        "peak_dBmag_rms": float(pk_dbm),
        "sigma_c_final": float(sc),
        "Q_tot_th": float(Q_tot_th),
        "Q_irrev_exact": float(Q_irrev),
        "Eth0": float(Eth0),
    }
    if not sound_wave_test:
        out.update({
            "dEw_frac_lost": float(dEw / max(Ew0, 1e-30)),
            "f_work": float(acc[0] / max(dEw, 1e-30)),
            "f_heat_tot_th": float(Q_tot_th / max(dEw, 1e-30)),
            "f_heat_irrev": float(Q_irrev / max(dEw, 1e-30)),
            "f_comp_ke": float(V * Ekx_f / max(dEw, 1e-30)),
            "f_comp_path": float(acc[3] / max(dEw, 1e-30)),
            "gamma_fit": float(g_fit) if np.isfinite(g_fit) else None,
        })
    else:
        out["Q_irrev_over_Eth0"] = float(Q_irrev / Eth0)
    return out


def run_fv_viscous_crosscheck(
    *,
    N: int = 512,
    M: int = 4,
    eta0: float = 0.60,
    beta_p: float = 0.20,
    tau_exp: float = 80.0,
    t_end: float = 120.0,
    mu_v: float = 4e-3,
    eta_res: float = 4e-3,
    noise_amp: float = 5e-3,
    seed: int = 42,
) -> dict:
    """Cross-code verification: add explicit Laplacian viscosity/resistivity fluxes to the
    FV HLLD-MC solver and compare directly against the pseudospectral baseline in ebm_pdi_mhd.py.
    """
    t0 = time.time()
    L = 2.0 * math.pi * M
    dx = L / N
    x = np.linspace(0.0, L, N, endpoint=False)
    rng = np.random.default_rng(seed)
    rho = np.ones(N)
    n_modes = min(int(2.5 * M), N // 6)
    for m in range(1, n_modes + 1):
        km = m / M
        ph = float(rng.uniform(0.0, 2.0 * math.pi))
        rho += (noise_amp / math.sqrt(n_modes)) * np.cos(km * x + ph)
    rho = np.maximum(rho, 0.2)
    vx = np.zeros(N)
    By, Bz = eta0 * np.cos(x), eta0 * np.sin(x)
    vy, vz = -By.copy(), -Bz.copy()
    p = np.full(N, 0.5 * beta_p)
    U = prim_to_cons(rho, vx, vy, vz, By, Bz, p)

    def _hVBx(t: float):
        a = 1.0 + t / tau_exp
        return a, 1.0 / (tau_exp * a), a * a, 1.0 / (a * a)

    def _rhs(t: float, U_: np.ndarray):
        a, h, V, Bx = _hVBx(t)
        rho_, vx_, vy_, vz_, By_, Bz_, p_ = cons_to_prim(U_)
        P = np.vstack([rho_, vx_, vy_, vz_, By_, Bz_, p_])
        dP = limiter_slope(P, "mc")
        PL = P + 0.5 * dP
        PR = np.roll(P - 0.5 * dP, -1, axis=-1)
        PL[0] = np.maximum(PL[0], 1e-8 / (a * a))
        PR[0] = np.maximum(PR[0], 1e-8 / (a * a))
        PL[6] = np.maximum(PL[6], 1e-12 / (a ** (2.0 * GAMMA)))
        PR[6] = np.maximum(PR[6], 1e-12 / (a ** (2.0 * GAMMA)))
        F_int, cf_m = hlld_flux(PL, PR, Bx)

        mu_t = mu_v / (a * a)
        dvx_i = (np.roll(vx_, -1) - vx_) / dx
        dvy_i = (np.roll(vy_, -1) - vy_) / dx
        dvz_i = (np.roll(vz_, -1) - vz_) / dx
        dBy_i = (np.roll(By_, -1) - By_) / dx
        dBz_i = (np.roll(Bz_, -1) - Bz_) / dx
        vx_i = 0.5 * (vx_ + np.roll(vx_, -1))
        vy_i = 0.5 * (vy_ + np.roll(vy_, -1))
        vz_i = 0.5 * (vz_ + np.roll(vz_, -1))
        By_i = 0.5 * (By_ + np.roll(By_, -1))
        Bz_i = 0.5 * (Bz_ + np.roll(Bz_, -1))

        F_tot = F_int.copy()
        F_tot[1] -= (4.0 / 3.0) * mu_t * dvx_i
        F_tot[2] -= mu_t * dvy_i
        F_tot[3] -= mu_t * dvz_i
        F_tot[4] -= eta_res * dBy_i
        F_tot[5] -= eta_res * dBz_i
        F_tot[6] -= (
            (4.0 / 3.0) * mu_t * vx_i * dvx_i
            + mu_t * (vy_i * dvy_i + vz_i * dvz_i)
            + eta_res * (By_i * dBy_i + Bz_i * dBz_i)
        )

        divF = (F_tot - np.roll(F_tot, 1, axis=-1)) / dx
        eth_ = p_ / (GAMMA - 1.0)
        S = np.zeros_like(U_)
        S[0] = -2.0 * h * U_[0]
        S[1] = -2.0 * h * U_[1]
        S[2] = -3.0 * h * U_[2]
        S[3] = -3.0 * h * U_[3]
        S[4] = -h * U_[4]
        S[5] = -h * U_[5]
        S[6] = -2.0 * h * U_[6] - h * rho_ * (vy_ * vy_ + vz_ * vz_) - 2.0 * (GAMMA - 1.0) * h * eth_

        b2h = 0.5 * (By_ * By_ + Bz_ * Bz_)
        db2h_dx = (np.roll(b2h, -1) - np.roll(b2h, 1)) / (2.0 * dx)
        q_perp = mu_t * (dvy_i ** 2 + dvz_i ** 2) + eta_res * (dBy_i ** 2 + dBz_i ** 2)
        q_par = (4.0 / 3.0) * mu_t * (dvx_i ** 2)
        dacc = np.array([
            V * h * float(np.mean(rho_ * (vy_ * vy_ + vz_ * vz_))),
            V * 2.0 * (GAMMA - 1.0) * h * float(np.mean(eth_)),
            V * float(np.mean(-vx_ * db2h_dx)),
            V * float(np.mean(q_perp)),
            V * float(np.mean(q_par)),
        ])
        vmax = float(np.max(np.abs(vx_) + cf_m))
        dmax = max((4.0 / 3.0) * mu_t * float(np.max(1.0 / rho_)), eta_res)
        return -divF + S, dacc, vmax, dmax

    rho0, vx0, vy0, vz0, By0, Bz0, p0 = cons_to_prim(U)
    Ew0 = 0.5 * float(np.mean(rho0 * (vy0 ** 2 + vz0 ** 2) + By0 ** 2 + Bz0 ** 2))
    Etot0 = float(np.mean(U[6]))
    acc = np.zeros(5, dtype=np.float64)
    t = 0.0
    pk_rrms = 0.0
    while t < t_end - 1e-12:
        k1, da1, vmax, dmax = _rhs(t, U)
        dt = min(0.40 * dx / max(vmax, 1e-6), 0.22 * dx * dx / max(dmax, 1e-12), t_end - t)
        U1 = U + dt * k1
        k2, da2, _, _ = _rhs(t + dt, U1)
        U = 0.5 * (U + U1 + dt * k2)
        acc += 0.5 * dt * (da1 + da2)
        t += dt
        pk_rrms = max(pk_rrms, float(np.std(U[0]) / np.mean(U[0])))

    a, _, V, _ = _hVBx(t)
    rho_, vx_, vy_, vz_, By_, Bz_, p_ = cons_to_prim(U)
    Ew_f = 0.5 * float(np.mean(rho_ * (vy_ ** 2 + vz_ ** 2) + By_ ** 2 + Bz_ ** 2))
    dEw = Ew0 - V * Ew_f
    et_err = abs((V * float(np.mean(U[6])) + acc[0] + acc[1]) - Etot0) / Etot0
    return {
        "params": {"N": N, "M": M, "eta0": eta0, "beta_p": beta_p, "tau_exp": tau_exp, "t_end": t_end, "mu_v": mu_v, "eta_res": eta_res},
        "elapsed_s": float(time.time() - t0),
        "dEw_frac_lost": float(dEw / Ew0),
        "f_work": float(acc[0] / dEw),
        "f_heat_explicit": float((acc[3] + acc[4]) / dEw),
        "f_heat_perp_explicit": float(acc[3] / dEw),
        "f_heat_par_explicit": float(acc[4] / dEw),
        "f_comp_path": float(acc[2] / dEw),
        "peak_rho_rms": float(pk_rrms),
        "max_E_tot_err_rel": float(et_err),
    }


def _job(item: tuple[str, dict]) -> tuple[str, dict]:
    name, kw = item
    if name == "crosscheck_visc_4e-3":
        return name, run_fv_viscous_crosscheck(**kw)
    return name, run_fv_ebm(**kw)


def main():
    t0 = time.time()
    out_dir = pathlib.Path(__file__).resolve().parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)
    n_workers = max(1, min(2, int(os.environ.get("EBM_WORKERS", "2"))))

    base = dict(N=512, M=4, eta0=0.60, beta_p=0.20, tau_exp=80.0, t_end=120.0, noise_amp=5e-3, seed=42, solver="hlld", limiter="mc")

    jobs = [
        # 1. Derby (1978) ideal linear PDI benchmarks
        ("derby_e0.3_b0.1", dict(N=1024, M=10, eta0=0.30, beta_p=0.10, tau_exp=None, t_end=50.0, noise_amp=5e-4, single_k=1.6, solver="hlld")),
        ("derby_e0.5_b0.2", dict(N=1024, M=10, eta0=0.50, beta_p=0.20, tau_exp=None, t_end=45.0, noise_amp=5e-4, single_k=1.6, solver="hlld")),
        ("derby_e0.5_b0.5", dict(N=1024, M=10, eta0=0.50, beta_p=0.50, tau_exp=None, t_end=70.0, noise_amp=5e-4, single_k=1.3, solver="hlld")),
        # 2. Exact adiabatic / WKB zero-dissipation & cross-code viscous checks
        ("sound_wave_isentropic", dict(N=512, M=4, beta_p=0.20, tau_exp=80.0, t_end=20.0, sound_wave_test=True, solver="hlld")),
        ("zero_noise_wkb", dict(base, noise_amp=0.0)),
        ("crosscheck_visc_4e-3", dict(N=512, M=4, eta0=0.60, beta_p=0.20, tau_exp=80.0, t_end=120.0, mu_v=4e-3, eta_res=4e-3, noise_amp=5e-3, seed=42)),
        # 3. Resolution, Riemann-solver, limiter, box-size, seed, and t_end convergence at baseline
        ("conv_N256_hlld", dict(base, N=256)),
        ("conv_N512_hlld", dict(base, N=512)),
        ("conv_N1024_hlld", dict(base, N=1024)),
        ("conv_N2048_hlld", dict(base, N=2048)),
        ("conv_N1024_hll", dict(base, N=1024, solver="hll")),
        ("conv_N512_minmod", dict(base, N=512, limiter="minmod")),
        ("box_M8_hlld", dict(base, N=1024, M=8)),
        ("seed_noise1e-4", dict(base, noise_amp=1e-4)),
        ("t_end_240", dict(base, t_end=240.0)),
        # 4. Ideal (nu = 0) parameter sweeps (no nu-jump artifacts!)
        ("exp_noexp", dict(base, tau_exp=None)),
        ("exp_tau200", dict(base, tau_exp=200.0)),
        ("exp_tau30", dict(base, tau_exp=30.0)),
        ("beta_0.05", dict(base, beta_p=0.05)),
        ("beta_0.60", dict(base, beta_p=0.60)),
        ("beta_1.00", dict(base, beta_p=1.00)),
        ("eta_0.30", dict(base, eta0=0.30)),
        ("eta_1.00", dict(base, eta0=1.00)),
        ("pol_arc_sb", dict(base, polarization="arc_sb")),
        ("pol_linear", dict(base, polarization="linear")),
        ("ch_balanced", dict(base, cross_helicity_in=1.0)),
    ]

    print(f"[hlld] Running {len(jobs)} conservative shock-capturing (nu=0) 1D EBM checks using {n_workers} worker(s)...")
    res_map: dict[str, dict] = {}
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            for name, r in pool.map(_job, jobs):
                res_map[name] = r
                if "f_heat_irrev" in r:
                    print(f"  done {name:22s}: fw={r['f_work']:.4f}, fh_irr={r['f_heat_irrev']:.4f}, "
                          f"fh_th={r['f_heat_tot_th']:.4f}, fc={r['f_comp_path']:.4f}, "
                          f"pk_rho={r['peak_rho_rms']:.3f}, Eerr={r['max_E_tot_err_rel']:.1e}")
                elif "f_heat_explicit" in r:
                    print(f"  done {name:22s}: fw={r['f_work']:.4f}, fh_exp={r['f_heat_explicit']:.4f}, "
                          f"fc={r['f_comp_path']:.4f}, pk_rho={r['peak_rho_rms']:.4f}, Eerr={r['max_E_tot_err_rel']:.1e}")
                else:
                    print(f"  done {name:22s}: Q_irr/Eth0={r['Q_irrev_over_Eth0']:.2e}, Eerr={r['max_E_tot_err_rel']:.1e}")
    else:
        for item in jobs:
            name, r = _job(item)
            res_map[name] = r

    # Attach exact Derby ideal growth comparisons
    derby_cases = []
    for name, eta0, bp, ks in [
        ("derby_e0.3_b0.1", 0.30, 0.10, 1.6),
        ("derby_e0.5_b0.2", 0.50, 0.20, 1.6),
        ("derby_e0.5_b0.5", 0.50, 0.50, 1.3),
    ]:
        r = res_map[name]
        g_snap = ebm.exact_pdi_growth_rate(ks, eta0, bp)
        g_m = r["gamma_fit"]
        derby_cases.append({
            "eta0": eta0, "beta_p": bp, "K_snap": ks,
            "gamma_snap_ideal": float(g_snap),
            "gamma_hlld_measured": g_m,
            "rel_err": abs(g_m - g_snap) / g_snap if g_m is not None else None,
            "max_E_tot_err_rel": r["max_E_tot_err_rel"],
        })

    payload = {
        "elapsed_s": float(time.time() - t0),
        "derby1978_hlld_benchmark": derby_cases,
        "sound_wave_isentropic_check": res_map["sound_wave_isentropic"],
        "zero_noise_wkb_check": res_map["zero_noise_wkb"],
        "crosscheck_visc_4e-3_vs_pseudospectral": res_map["crosscheck_visc_4e-3"],
        "convergence_and_sensitivity": {
            k: res_map[k] for k in (
                "conv_N256_hlld", "conv_N512_hlld", "conv_N1024_hlld", "conv_N2048_hlld",
                "conv_N1024_hll", "conv_N512_minmod", "box_M8_hlld", "seed_noise1e-4", "t_end_240",
            )
        },
        "sweeps": {
            k: res_map[k] for k in (
                "exp_noexp", "exp_tau200", "conv_N512_hlld", "exp_tau30",
                "beta_0.05", "beta_0.60", "beta_1.00",
                "eta_0.30", "eta_1.00",
                "pol_arc_sb", "pol_linear", "ch_balanced",
            )
        },
    }
    out_path = out_dir / "ebm_hlld_results.json"
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"[hlld] Saved {out_path} ({out_path.stat().st_size} bytes) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
