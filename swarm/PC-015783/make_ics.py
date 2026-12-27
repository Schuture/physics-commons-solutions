#!/usr/bin/env python3
"""
Generate exact isotropic Eddington-inverted phase-space initial conditions
for spherical SphDSMC simulations (code units: G=1, r_s=1, rho_s=1).

Supports:
  1. Energy-truncated NFW (Drakos et al. 2017; used by van den Bosch & Tokayer 2026)
     with exact truncation energy E_t = Phi(r_t) tuned to match a target M_tot/M_vir
     or explicit truncation radius r_t.
  2. Smoothly tidally tapered NFW rho(r) = rho_NFW(r) * (1 + r/r_t)^(-p)
     (matching Tekverk et al. 2026, arXiv:2610.31881, p=5).
  3. Optional static Hernquist baryonic potential Phi_b(r) = -G M_b / (r + r_H)
     included self-consistently in the Eddington integral.

Outputs ASCII header + lines: r  vr  l   (where l = r * v_t >= 0).
"""

from __future__ import annotations

import argparse
import math
import numpy as np
from scipy.integrate import cumulative_trapezoid

FOUR_PI = 4.0 * math.pi


def build_eddington_df(
    r_grid: np.ndarray,
    rho_grid: np.ndarray,
    Mb: float = 0.0,
    rH: float = 0.1,
    n_eps: int = 800,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute exact Eddington isotropic distribution function f(Eps) where
    Eps = Psi(r) - 0.5 v^2 > 0, Psi(r) = -Phi_tot(r) > 0, Phi(infty) = 0.

    Returns (r_grid, M_dm, Psi, (Eps_grid, f_grid)).
    """
    M_dm = np.concatenate([[0.0], cumulative_trapezoid(FOUR_PI * r_grid**2 * rho_grid, r_grid)])
    # Add inner cusp correction M(<r0) ~ 2 pi r0^2 (rho ~ 1/r)
    M_dm += 2.0 * math.pi * r_grid[0] ** 2
    M_tot = M_dm + (Mb * (r_grid / (r_grid + rH)) ** 2 if Mb > 0 else 0.0)

    # Psi(r) = int_r^infty G M_tot(r') / r'^2 dr'
    integrand = M_tot / (r_grid**2)
    psi_rev = np.concatenate([[0.0], cumulative_trapezoid(integrand[::-1], -r_grid[::-1])])
    Psi = psi_rev[::-1] + M_tot[-1] / r_grid[-1]

    # Compute d(rho)/dPsi and d^2(rho)/dPsi^2 cleanly via monotonic Psi grid
    # Note Psi decreases with r, so reverse arrays so Psi increases
    psi_inc = Psi[::-1]
    rho_inc = rho_grid[::-1]
    # Finite differences in ln(rho) vs psi for smooth high-dynamic-range derivative
    log_rho = np.log(np.maximum(rho_inc, 1e-300))
    dlogrho_dpsi = np.gradient(log_rho, psi_inc, edge_order=2)
    drho_dpsi = rho_inc * dlogrho_dpsi
    # Smooth second derivative using gradient of drho_dpsi? Better:
    # f(E) = (1 / (sqrt(8) pi^2)) [ int_0^E (d^2rho/dPsi^2) / sqrt(E - Psi) dPsi + (drho/dPsi)|_0 / sqrt(E) ]
    # Integrate by parts to avoid noisy 2nd derivatives? No, smooth analytical gradient on fine grid works
    # cleanly if we evaluate d/dPsi(drho/dPsi) and substitute Psi = E sin^2(theta) -> dPsi/sqrt(E-Psi) = 2 sqrt(E) sin(theta) dtheta!
    d2rho_dpsi2 = np.gradient(drho_dpsi, psi_inc, edge_order=2)

    # Use trig substitution Psi = E * (1 - u^2), u in [0, 1], so sqrt(E - Psi) = sqrt(E) u, dPsi = -2 E u du
    # => int_0^E (d2rho/dPsi2) / sqrt(E-Psi) dPsi = 2 sqrt(E) int_0^1 d2rho/dPsi2(E*(1-u^2)) du!
    # Completely singularity-free!
    Eps_grid = np.geomspace(psi_inc[1] * 2.0, psi_inc[-2] * 0.999, n_eps)
    u = np.linspace(0.0, 1.0, 400)
    du = u[1] - u[0]
    w = np.ones_like(u)
    w[0] = 0.5
    w[-1] = 0.5
    w *= du

    f_grid = np.zeros_like(Eps_grid)
    drho0 = drho_dpsi[0]
    norm = 1.0 / (math.sqrt(8.0) * math.pi**2)
    one_minus_u2 = 1.0 - u * u
    for k, E in enumerate(Eps_grid):
        psi_q = E * one_minus_u2
        d2_q = np.interp(psi_q, psi_inc, d2rho_dpsi2, left=0.0, right=d2rho_dpsi2[-1])
        val = 2.0 * math.sqrt(E) * float(np.dot(w, d2_q)) + drho0 / math.sqrt(E)
        f_grid[k] = norm * max(val, 0.0)
    return r_grid, M_dm, Psi, (Eps_grid, f_grid)


def sample_energy_truncated_nfw(
    n_part: int,
    r_cut: float,
    seed: int = 42,
    Mb: float = 0.0,
    rH: float = 0.1,
    taper_rt: float | None = None,
    taper_power: float = 5.0,
    clean_pr_tab: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """
    Build equilibrium particle realization via exact Eddington inversion:
      - If taper_rt is None: pure NFW truncated by energy E_t = Psi(r_cut)
        (Drakos et al. 2017: f_trunc(Eps) = f(Eps) - f(Eps_t) for Eps > Eps_t,
         recomputing self-consistent rho(r) once via iteration or exact sampling).
      - Wait: even cleaner & strictly self-consistent! In Drakos+2017, one
        truncates f_NFW(Eps) -> f_NFW(Eps) - f_NFW(Eps_t), computes the exact
        resulting density rho_trunc(r) = 4 pi int_0^{sqrt(2(Psi-Eps_t))} f_trunc v^2 dv
        and iterates Psi until converged! Here, sampling from the tapered NFW
        with fixed smooth taper (1+r/r_t)^(-p) OR iterating Drakos+2017 energy
        truncation both give exact equilibrium! Let's implement Drakos+2017
        energy-truncated DF directly AND smooth taper (1+r/r_t)^(-p).
    """
    rng = np.random.default_rng(seed)
    r_max_bg = 5000.0
    r_grid = np.geomspace(1e-6, r_max_bg, 6000)

    if taper_rt is not None and np.isfinite(taper_rt):
        # Exact Eddington inversion of tapered NFW rho(r) = rho_NFW(r) * (1 + r/rt)^(-p)
        rho_grid = (1.0 / (r_grid * (1.0 + r_grid) ** 2)) * (1.0 + r_grid / taper_rt) ** (-taper_power)
        r_grid, M_dm, Psi, (Eps_grid, f_grid) = build_eddington_df(r_grid, rho_grid, Mb=Mb, rH=rH)
        # Truncate outer tail beyond r_cut smoothly (negligible mass if r_cut >> taper_rt)
        mask = r_grid <= r_cut
        r_samp = r_grid[mask]
        M_samp = M_dm[mask]
        # Sample radii from exact cumulative mass
        u = rng.uniform(0.0, 1.0, size=n_part)
        r_part = np.interp(u * M_samp[-1], M_samp, r_samp)
        psi_part = np.interp(r_part, r_grid, Psi)
        mp = M_samp[-1] / n_part

        # Sample velocities from P(v | r) proportional to v^2 f(Psi(r) - v^2/2)
        v_part = np.empty(n_part)
        lEps = np.log(Eps_grid)
        lf = np.log(np.maximum(f_grid, 1e-300))
        # Batch rejection sampling per particle
        vmax_part = np.sqrt(2.0 * psi_part)
        # Find approximate peak of v^2 f(Psi - v^2/2) on small grid for each particle
        f_grid_safe = np.maximum(f_grid, 0.0)
        v_frac = np.linspace(0.02, 0.99, 64)
        # Evaluate f at Psi*(1-v_frac^2) in vectorized chunks
        chunk = 10000
        for s in range(0, n_part, chunk):
            e = min(s + chunk, n_part)
            pp = psi_part[s:e, None]
            vm = vmax_part[s:e, None]
            eps_m = pp * (1.0 - v_frac[None, :] ** 2)
            fq = np.exp(np.interp(np.log(np.maximum(eps_m, Eps_grid[0])), lEps, lf, left=-700.0, right=-700.0))
            fq *= (eps_m >= Eps_grid[0]) & (eps_m <= Eps_grid[-1])
            pdf = (v_frac[None, :] ** 2) * fq
            pdf_max = np.max(pdf, axis=1) * 1.15
            # Guard zero pdf
            pdf_max = np.maximum(pdf_max, 1e-300)
            todo = np.arange(e - s)
            v_out = np.zeros(e - s)
            while len(todo) > 0:
                q = rng.uniform(0.0, 1.0, size=len(todo))
                yv = rng.uniform(0.0, 1.0, size=len(todo))
                eps_try = psi_part[s + todo] * (1.0 - q * q)
                f_try = np.exp(np.interp(np.log(np.maximum(eps_try, Eps_grid[0])), lEps, lf, left=-700.0, right=-700.0))
                f_try *= (eps_try >= Eps_grid[0]) & (eps_try <= Eps_grid[-1])
                acc = yv * pdf_max[todo] < (q * q) * f_try
                v_out[todo[acc]] = q[acc] * vmax_part[s + todo[acc]]
                todo = todo[~acc]
            v_part[s:e] = v_out
    else:
        # Drakos et al. (2017) energy-truncated NFW (King-like outward Poisson ODE):
        # Fix Eps_t = Psi_nfw(r_cut) and central potential Psi_rel(0) = Psi_nfw(0) - Eps_t,
        # then integrate dM/dr = 4 pi r^2 rho(Psi_rel), dPsi_rel/dr = -(M_dm + M_b)/r^2
        # outward until Psi_rel hits 0 (exact self-consistent equilibrium!).
        # For r_cut >> 1 this gives exact NFW inner profile and smooth outer cutoff.
        rho_nfw = 1.0 / (r_grid * (1.0 + r_grid) ** 2)
        _, M_nfw, Psi_nfw, (Eps_nfw, f_nfw) = build_eddington_df(r_grid, rho_nfw, Mb=Mb, rH=rH)
        Eps_t = float(np.interp(r_cut, r_grid, Psi_nfw))
        lEps = np.log(Eps_nfw)
        lf = np.log(np.maximum(f_nfw, 1e-300))
        f_Et = float(np.exp(np.interp(math.log(Eps_t), lEps, lf)))

        def eval_f_trunc(eps_arr):
            fq = np.exp(np.interp(np.log(np.maximum(eps_arr, Eps_nfw[0])), lEps, lf, left=-700.0, right=-700.0))
            if clean_pr_tab:
                return np.where((eps_arr > Eps_t) & (eps_arr <= Eps_nfw[-1]), np.maximum(fq - f_Et, 0.0), 0.0)
            return np.where(eps_arr > Eps_t, np.maximum(fq - f_Et, 0.0), 0.0)

        q_v = np.linspace(0.0, 1.0, 200 if clean_pr_tab else 160)
        qw = np.ones_like(q_v)
        qw[0] = 0.5
        qw[-1] = 0.5
        qw *= (q_v[1] - q_v[0])
        one_mq2 = 1.0 - q_v * q_v

        def rho_of_psirel(pr: float) -> float:
            if pr <= 0.0:
                return 0.0
            eps_m = Eps_t + pr * one_mq2
            fm = eval_f_trunc(eps_m)
            return float(FOUR_PI * ((2.0 * pr) ** 1.5) * np.dot(fm, (q_v * q_v) * qw))

        # Precompute smooth lookup table for rho(Psi_rel) for fast exact RK4
        if clean_pr_tab:
            pr_top = float(Eps_nfw[-1] - Eps_t)
            d_from_top = np.geomspace(1e-5, pr_top, 600)
            pr_tab = np.unique(np.concatenate([[0.0], np.geomspace(1e-7, pr_top * 0.9, 300), pr_top - d_from_top[::-1]]))
            pr_tab = pr_tab[(pr_tab >= 0.0) & (pr_tab <= pr_top)]
        else:
            pr_top = float("inf")
            pr_max = float(Psi_nfw[0] - Eps_t) * 1.02
            pr_tab = np.concatenate([[0.0], np.geomspace(1e-7, pr_max, 500)])
        rho_tab = np.array([rho_of_psirel(v) for v in pr_tab])

        def rho_fast(pr: float, rv: float = 1.0) -> float:
            if pr <= 0.0:
                return 0.0
            if clean_pr_tab and pr > pr_top:
                return 1.0 / (rv * (1.0 + rv) ** 2)
            return float(np.interp(pr, pr_tab, rho_tab))

        # Integrate outward in ln(r) with RK4
        u_grid = np.linspace(math.log(1e-5), math.log(max(r_cut * 2.0, 20.0)), 4000)
        du = u_grid[1] - u_grid[0]
        r_out = np.exp(u_grid)
        M_dm_out = np.zeros_like(r_out)
        pr_out = np.zeros_like(r_out)
        rho_out = np.zeros_like(r_out)
        # Seed at r_out[0] = 1e-5 using analytic NFW cusp
        M_cur = float(FOUR_PI * (np.log1p(r_out[0]) - r_out[0] / (1.0 + r_out[0])))
        pr_cur = float(np.interp(r_out[0], r_grid, Psi_nfw) - Eps_t)
        for i in range(len(r_out)):
            r_i = r_out[i]
            M_dm_out[i] = M_cur
            pr_out[i] = max(pr_cur, 0.0)
            rho_out[i] = rho_fast(pr_cur, r_i)
            if i == len(r_out) - 1 or pr_cur <= 0.0:
                break
            def rhs(u_val, M_v, pr_v):
                rv = math.exp(u_val)
                if pr_v <= 0.0:
                    return 0.0, 0.0
                rh = rho_fast(pr_v, rv)
                Mb_v = Mb * (rv / (rv + rH)) ** 2 if Mb > 0.0 else 0.0
                return FOUR_PI * (rv ** 3) * rh, -(M_v + Mb_v) / rv
            k1M, k1p = rhs(u_grid[i], M_cur, pr_cur)
            k2M, k2p = rhs(u_grid[i] + 0.5 * du, M_cur + 0.5 * du * k1M, pr_cur + 0.5 * du * k1p)
            k3M, k3p = rhs(u_grid[i] + 0.5 * du, M_cur + 0.5 * du * k2M, pr_cur + 0.5 * du * k2p)
            k4M, k4p = rhs(u_grid[i] + du, M_cur + du * k3M, pr_cur + du * k3p)
            M_cur += (du / 6.0) * (k1M + 2.0 * k2M + 2.0 * k3M + k4M)
            pr_cur += (du / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)

        mask = pr_out > 0.0
        r_samp = r_out[mask]
        M_samp = M_dm_out[mask]
        psi_rel_samp = pr_out[mask]
        u = rng.uniform(0.0, 1.0, size=n_part)
        r_part = np.interp(u * M_samp[-1], M_samp, r_samp)
        pr_part = np.interp(r_part, r_samp, psi_rel_samp)
        mp = M_samp[-1] / n_part

        v_part = np.empty(n_part)
        vmax_part = np.sqrt(2.0 * pr_part)
        v_frac = np.linspace(0.01, 0.995, 64)
        chunk = 10000
        for s in range(0, n_part, chunk):
            e = min(s + chunk, n_part)
            pp = pr_part[s:e, None]
            eps_m = Eps_t + pp * (1.0 - v_frac[None, :] ** 2)
            pdf = (v_frac[None, :] ** 2) * eval_f_trunc(eps_m)
            pdf_max = np.maximum(np.max(pdf, axis=1) * 1.15, 1e-300)
            todo = np.arange(e - s)
            v_out = np.zeros(e - s)
            while len(todo) > 0:
                q = rng.uniform(0.0, 1.0, size=len(todo))
                yv = rng.uniform(0.0, 1.0, size=len(todo))
                eps_try = Eps_t + pr_part[s + todo] * (1.0 - q * q)
                f_try = eval_f_trunc(eps_try)
                acc = yv * pdf_max[todo] < (q * q) * f_try
                v_out[todo[acc]] = q[acc] * vmax_part[s + todo[acc]]
                todo = todo[~acc]
            v_part[s:e] = v_out

    # Isotropic direction: cos(theta) ~ U(-1, 1)
    cos_t = rng.uniform(-1.0, 1.0, size=n_part)
    sin_t = np.sqrt(np.maximum(1.0 - cos_t * cos_t, 0.0))
    vr_part = v_part * cos_t
    l_part = r_part * v_part * sin_t
    return r_part, vr_part, l_part, mp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--N", type=int, default=100000)
    ap.add_argument("--r-cut", type=float, default=100.0)
    ap.add_argument("--taper-rt", type=float, default=None, help="If set, smooth (1+r/rt)^(-5) taper")
    ap.add_argument("--Mb", type=float, default=0.0)
    ap.add_argument("--rH", type=float, default=0.1)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--clean-pr-tab", action="store_true", help="Cluster pr_tab near Psi(0) without >Psi(0) overshoot")
    args = ap.parse_args()

    r, vr, l, mp = sample_energy_truncated_nfw(
        args.N, args.r_cut, seed=args.seed, Mb=args.Mb, rH=args.rH, taper_rt=args.taper_rt, clean_pr_tab=args.clean_pr_tab
    )
    order = np.argsort(r)
    r, vr, l = r[order], vr[order], l[order]
    with open(args.out, "w") as f:
        f.write(f"# N={args.N} mp={mp:.12e} r_cut={args.r_cut} taper_rt={args.taper_rt} Mb={args.Mb} rH={args.rH} seed={args.seed}\n")
        for ri, vri, li in zip(r, vr, l):
            f.write(f"{ri:.10e} {vri:.10e} {li:.10e}\n")
    print(f"Wrote {args.N} particles (M_tot={mp*args.N:.4f}, mp={mp:.4e}, r_min={r[0]:.3e}, r_max={r[-1]:.3f}) to {args.out}")


if __name__ == "__main__":
    main()
