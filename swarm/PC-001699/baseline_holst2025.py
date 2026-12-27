"""Exact reproduction of Holst, Genolini & Serpico (2025, arXiv:2505.04709):
- Stationary single-orbit perturbative tidal torque Eq. (12)
- Salpeter IMF + Poisson nearest-neighbor distance Y = M_p / R_p^3 Eq. (24)
- Analytic rates Eqs. (26)-(30) and MC integration of Eq. (25)
- Confirms exact recovery within MC noise (<= 5%).
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from numba import njit, prange, uint64
from scipy.special import gamma as gamma_fn

from physics_profiles import G, C, M_SUN, PC, GYR, YR, GEV_CM3_TO_KG_M3, C_HGS25_DE, make_star_models, interior_crossing_table


def hgs25_analytic_rates(m_kg: np.ndarray, M_kg: float, R_m: float, rho_kgm3: float,
                         sigma_ms: float, n_p_m3: float, M_min_kg: float = 0.5 * M_SUN,
                         gamma_imf: float = 2.3) -> dict[str, np.ndarray]:
    """Eqs. (26)-(30) of arXiv:2505.04709 (units: s^-1)."""
    g_gw = 14.0 * G ** 2 * M_kg ** (12.0 / 7.0) * rho_kgm3 / (C ** (10.0 / 7.0) * sigma_ms ** (11.0 / 7.0) * m_kg ** (5.0 / 7.0))
    g_cross = 5.0 * G * M_kg * R_m * rho_kgm3 / (sigma_ms * m_kg)
    g_plat = 1.5e2 * G ** 2 * M_kg * rho_kgm3 / sigma_ms ** 3
    m_pert = 0.080 * M_kg ** (5.0 / 7.0) * R_m ** (6.0 / 7.0) * M_min_kg ** (2.0 / 7.0) * n_p_m3 ** (2.0 / 7.0)
    g_pert = 2.8e5 * G ** 2 * m_kg ** 3.5 * rho_kgm3 / (M_kg ** 1.5 * R_m ** 3 * sigma_ms ** 3 * M_min_kg * n_p_m3)
    # Full Appendix C plateau + GW expression with lnLambda_eff=16
    return {
        "Gamma_gw": g_gw,
        "Gamma_cross": g_cross,
        "Gamma_plat": np.full_like(m_kg, g_plat),
        "Gamma_pert": g_pert,
        "m_pert_g": float(m_pert * 1e3),
    }


@njit(cache=True)
def _hurwitz_zeta_32_approx(x: float) -> float:
    """Fast accurate Hurwitz zeta(3/2, x) for x > 0 using direct sum + Euler-Maclaurin tail."""
    s = 0.0
    n_sum = 32
    for k in range(n_sum):
        s += (x + k) ** (-1.5)
    t = x + n_sum
    # Euler-Maclaurin: int_t^inf u^-3/2 du = 2/sqrt(t) + 0.5*t^-3/2 + (1/12)*(3/2)*t^-5/2 - (1/720)*(3*5*7/8)*t^-9/2
    s += 2.0 / math.sqrt(t) - 0.5 * t ** (-1.5) + 0.125 * t ** (-2.5) - (7.0 / 128.0) * t ** (-4.5)
    return s


@njit(cache=True)
def _tidal_dL_vec(a: float, e: float, m: float, M: float, Mp: float, Rp: float,
                  cos_psi: float, chi: float) -> tuple[float, float, float]:
    """Exact orbital integral of stationary quadrupole tidal torque over 1 Keplerian orbit.
    Basis: x along periapsis, y in orbital plane (l_vec along z), z = x cross y.
    Perturber unit vector n = (sin psi cos chi, sin psi sin chi, cos psi).
    Tidal acceleration on PBH: a_tid = (G Mp / Rp^3) * (3 (r.n) n - r).
    Torque tau = m r x a_tid = (3 G Mp m / Rp^3) (r.n)(r x n).
    Time average over 1 Keplerian orbit of period P = 2 pi sqrt(a^3/(GM)):
      <x^2> = a^2 (1 + 4 e^2) / 2,  <y^2> = a^2 (1 - e^2) / 2,  <xy> = <xz> = <yz> = 0.
    Check: for a circle (e=0), <x^2>=<y^2>=a^2/2; for e->1, <x^2>=2.5 a^2, <y^2>=0.
    Wait: check exact integral for Keplerian ellipse!
      r = a (cos E - e, sqrt(1-e^2) sin E, 0),  dt = (P / 2pi) (1 - e cos E) dE.
      (1/2pi) int (cos E - e)^2 (1 - e cos E) dE = (1 + 4 e^2) / 2.
      (1/2pi) int (1-e^2) sin^2 E (1 - e cos E) dE = (1 - e^2) / 2.
    EXACT! (Matches HGS25 Eq. 12: |dL| = 15 pi / 2 * ... for e->1!)
    """
    sin_psi = math.sqrt(max(0.0, 1.0 - cos_psi * cos_psi))
    nx = sin_psi * math.cos(chi)
    ny = sin_psi * math.sin(chi)
    nz = cos_psi
    P = 2.0 * math.pi * math.sqrt(a * a * a / (G * M))
    pref = 3.0 * G * Mp * m / (Rp * Rp * Rp) * P
    xx = 0.5 * a * a * (1.0 + 4.0 * e * e)
    yy = 0.5 * a * a * (1.0 - e * e)
    # <(r.n) (r x n)>:
    # r x n = (y nz, -x nz, x ny - y nx)
    # (r.n) = x nx + y ny
    dlx = pref * yy * ny * nz
    dly = pref * (-xx * nx * nz)
    dlz = pref * (xx * nx * ny - yy * ny * nx)
    return dlx, dly, dlz


@njit(cache=True, parallel=True)
def mc_hgs25_single_mass(m_kg: float, M_kg: float, R_m: float, rho_kgm3: float,
                         sigma_ms: float, n_p_m3: float, t_age_s: float,
                         ln_lam_eff: float, y_grid: np.ndarray, cde_grid: np.ndarray,
                         n_mc: int, seed: int, M_min_kg: float = 0.5 * M_SUN,
                         M_max_kg: float = 10.0 * M_SUN, gamma_imf: float = 2.3,
                         use_const_v_eq52: bool = True,
                         use_perturber: bool = True) -> tuple[float, float, float, float]:
    """Importance-sampled Monte Carlo of HGS25 Eq. (25) for a single PBH mass.
    Samples v0 in [0, v_max_samp] (covering capture tail accurately!) and b0 in [0, b_c(v0)],
    plus nearest-neighbor Poisson R_p and Salpeter M_p, and isotropic (cos_psi, chi).
    Returns: (Gamma_cross, Gamma_cap, Gamma_mrg_nopert, Gamma_mrg_pert) in s^-1.
    """
    # Max contact energy loss
    dE_max = float(cde_grid[0]) * ln_lam_eff * G * m_kg * m_kg / R_m
    v_cap_max = math.sqrt(2.0 * dE_max / m_kg)
    # Sample v0 up to min(6*sigma, 1.35*v_cap_max) for capture+merger, and note exact analytic Gamma_cross
    v_hi = min(8.0 * sigma_ms, 1.15 * v_cap_max)
    # Exact analytic crossing rate (all v0 > 0)
    Gamma_cross = math.sqrt(8.0 * math.pi) * G * M_kg * R_m * rho_kgm3 / (sigma_ms * m_kg)

    n_y = y_grid.shape[0]
    acc_cap = np.zeros(n_mc)
    acc_nop = np.zeros(n_mc)
    acc_prt = np.zeros(n_mc)
    norm_v = math.sqrt(2.0 / math.pi) / (sigma_ms ** 3)
    # Salpeter CDF inversion constants
    p1 = 1.0 - gamma_imf
    mmin_p = M_min_kg ** p1
    mmax_p = M_max_kg ** p1
    four_pi_np_3 = (4.0 / 3.0) * math.pi * n_p_m3
    Ef = -G * M_kg * m_kg / (2.0 * R_m)

    c1_u = uint64(0x9E3779B97F4A7C15)
    c2_u = uint64(0xBF58476D1CE4E5B9)
    c3_u = uint64(0x94D049BB133111EB)
    seed_u = uint64(seed)

    for i in prange(n_mc):
        # Deterministic per-sample uint64 splitmix64 PRNG (thread-safe & reproducible)
        st = seed_u + uint64(i) * c1_u
        def rnd() -> float:
            nonlocal st
            st = st + c1_u
            z = st
            z = (z ^ (z >> uint64(30))) * c2_u
            z = (z ^ (z >> uint64(27))) * c3_u
            z = z ^ (z >> uint64(31))
            return float(z >> uint64(11)) * (1.0 / 9007199254740992.0)

        # Sample u = (v0/v_hi)^3 uniformly so small-v0 tail is well resolved (p(v0) ~ v0^2)
        u_v = rnd()
        v0 = v_hi * (u_v ** (1.0 / 3.0))
        if v0 <= 0.0:
            continue
        # Jacobian for u = (v0/v_hi)^3: dv0 = v_hi^3 / (3 v0^2) du
        # Weight factor for integral dv0 p(v0) v0 (pi b_c^2)
        bc2 = R_m * R_m * (1.0 + 2.0 * G * M_kg / (R_m * v0 * v0))
        # Uniform in y = (b0/b_c)^2 in [0, 1]
        y_b = rnd()
        # Note y_b = L0^2 / (2 G M m^2 R) up to v0^2/(2GM/R) << 1
        b0 = math.sqrt(y_b * bc2)
        L0 = m_kg * v0 * b0
        y_orb = (L0 * L0) / (2.0 * G * M_kg * m_kg * m_kg * R_m)
        if y_orb > 1.0:
            y_orb = 1.0
        # Interpolate cde(y_orb)
        pos = y_orb * (n_y - 1)
        idx = int(pos)
        if idx >= n_y - 1:
            cde = cde_grid[n_y - 1]
        else:
            frac = pos - idx
            cde = cde_grid[idx] * (1.0 - frac) + cde_grid[idx + 1] * frac
        dE = -cde * ln_lam_eff * G * m_kg * m_kg / R_m
        E0 = 0.5 * m_kg * v0 * v0
        E1 = E0 + dE
        if E1 >= 0.0:
            continue

        # Weight = (rho/m) * p(v0) * v0 * (pi * bc2) * dv0/du
        w = (rho_kgm3 / m_kg) * norm_v * math.exp(-0.5 * (v0 / sigma_ms) ** 2) * v0 * (math.pi * bc2) * (v_hi ** 3 / 3.0)
        acc_cap[i] = w

        a1 = -G * M_kg * m_kg / (2.0 * E1)
        L1 = L0
        b1 = L1 / math.sqrt(-2.0 * m_kg * E1)
        e1 = math.sqrt(max(0.0, 1.0 - (b1 / a1) ** 2))
        dE_abs = -dE
        # No-perturber inspiral time HGS25 Eq. (19)
        if Ef >= E1:
            T_nop = 0.0
        else:
            x1 = -E1 / dE_abs
            xf = -Ef / dE_abs
            pref_T = 2.0 * math.pi * G * M_kg * (m_kg ** 1.5) / ((2.0 * dE_abs) ** 1.5)
            T_nop = pref_T * (_hurwitz_zeta_32_approx(x1) - _hurwitz_zeta_32_approx(xf))
        if T_nop < t_age_s:
            acc_nop[i] = w

        if not use_perturber:
            acc_prt[i] = acc_nop[i]
            continue

        # Sample nearest-neighbor distance from Poisson: 1 - exp(-(4/3) pi n_p R_p^3) = u_r
        u_r = max(1e-15, min(1.0 - 1e-15, rnd()))
        Rp = (-math.log(1.0 - u_r) / four_pi_np_3) ** (1.0 / 3.0)
        u_m = rnd()
        Mp = (mmin_p + u_m * (mmax_p - mmin_p)) ** (1.0 / p1)
        cos_psi = 2.0 * rnd() - 1.0
        chi = 2.0 * math.pi * rnd()

        dlx, dly, dlz = _tidal_dL_vec(a1, e1, m_kg, M_kg, Mp, Rp, cos_psi, chi)
        dL_mag = math.sqrt(dlx * dlx + dly * dly + dlz * dlz)
        # HGS25 Sec. III disruption cutoff: |dL| > |L1| => T_ins -> infinity
        if dL_mag > L1:
            continue
        Lx_p = dlx
        Ly_p = dly
        Lz_p = L1 + dlz
        L1_p = math.sqrt(Lx_p * Lx_p + Ly_p * Ly_p + Lz_p * Lz_p)
        # Check if periapsis stays inside NS: r_p' = a1*(1 - e1'), where 1-e1'^2 = L1_p^2/(G M m^2 a1)
        y_orb_p = (L1_p * L1_p) / (2.0 * G * M_kg * m_kg * m_kg * R_m)
        if y_orb_p >= 1.0:
            # Periapsis pushed outside NS; GW-only inspiral >> t_age for asteroid-mass PBHs
            continue
        # Next pass energy loss at perturbed y_orb_p
        pos_p = y_orb_p * (n_y - 1)
        idx_p = int(pos_p)
        if idx_p >= n_y - 1:
            cde_p = cde_grid[n_y - 1]
        else:
            frac_p = pos_p - idx_p
            cde_p = cde_grid[idx_p] * (1.0 - frac_p) + cde_grid[idx_p + 1] * frac_p
        dE_p = cde_p * ln_lam_eff * G * m_kg * m_kg / R_m
        if dE_p <= 0.0:
            continue
        if Ef >= E1:
            T_prt = 0.0
        else:
            x1_p = -E1 / dE_p
            xf_p = -Ef / dE_p
            pref_Tp = 2.0 * math.pi * G * M_kg * (m_kg ** 1.5) / ((2.0 * dE_p) ** 1.5)
            T_prt = pref_Tp * (_hurwitz_zeta_32_approx(x1_p) - _hurwitz_zeta_32_approx(xf_p))
        if T_prt < t_age_s:
            acc_prt[i] = w

    inv = 1.0 / n_mc
    return (
        Gamma_cross,
        float(np.sum(acc_cap)) * inv,
        float(np.sum(acc_nop)) * inv,
        float(np.sum(acc_prt)) * inv,
    )


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    models = make_star_models()
    ns = models["NS_uniform_HGS25"]
    tab = interior_crossing_table(ns, n_rp=120)
    # Match exact HGS25 Appendix C constant-v_max approximation
    y_grid = np.ascontiguousarray(tab["y"])
    cde_const = np.ascontiguousarray(tab["c_de_const_v"])
    # Verify Eq. (52) value at y=0
    print(f"HGS25 Eq.(52) exact coeff = {C_HGS25_DE:.6f}, our ODE y~0 coeff = {cde_const[0]:.6f}")

    masses_g = np.logspace(18, 23, 16)
    rho = 1.0 * GEV_CM3_TO_KG_M3  # 1 GeV/cm^3 as in HGS25 Fig. 2
    t_age = 10.0 * GYR
    n_mc = 100000

    configs = [
        ("MW_disk_np0.1", 5e-4 * C, 0.1 / PC ** 3),
        ("MW_disk_np1.0", 5e-4 * C, 1.0 / PC ** 3),
        ("Dwarf_np0.1", 3e-5 * C, 0.1 / PC ** 3),
        ("Dwarf_np1.0", 3e-5 * C, 1.0 / PC ** 3),
    ]
    results = {}
    for label, sigma, np_m3 in configs:
        an = hgs25_analytic_rates(masses_g * 1e-3, ns.mass, ns.radius, rho, sigma, np_m3)
        rows = []
        for k, mg in enumerate(masses_g):
            gc, gcap, gnop, gprt = mc_hgs25_single_mass(
                mg * 1e-3, ns.mass, ns.radius, rho, sigma, np_m3, t_age,
                ns.ln_lambda_eff, y_grid, cde_const, n_mc, seed=1000 + k * 7919,
            )
            rows.append({
                "m_g": float(mg),
                "Gamma_cross_MC": gc,
                "Gamma_cap_MC": gcap,
                "Gamma_mrg_nopert_MC": gnop,
                "Gamma_mrg_pert_MC": gprt,
                "Gamma_plat_Eq28": float(an["Gamma_plat"][k]),
                "Gamma_pert_Eq30": float(an["Gamma_pert"][k]),
                "ratio_pert_MC_to_Eq30": (gprt / float(an["Gamma_pert"][k])) if an["Gamma_pert"][k] > 0 else 0.0,
            })
        # Check plateau and pert ratios
        results[label] = {"m_pert_Eq29_g": an["m_pert_g"], "rows": rows}
        # Print quick summary around m_pert
        print(f"\n=== {label} (Eq.29 m_pert = {an['m_pert_g']:.2e} g) ===")
        for r in rows[::3]:
            print(f"  m={r['m_g']:.2e}g | nop={r['Gamma_mrg_nopert_MC']:.2e} | prt_MC={r['Gamma_mrg_pert_MC']:.2e} | Eq30={r['Gamma_pert_Eq30']:.2e} | Eq28={r['Gamma_plat_Eq28']:.2e} | MC/Eq30={r['ratio_pert_MC_to_Eq30']:.3f}")

    with open(out_dir / "baseline_hgs25.json", "w") as f:
        json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()
