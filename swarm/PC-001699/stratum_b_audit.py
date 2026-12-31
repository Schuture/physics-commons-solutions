"""Stratum-B (a_1 > 2.5 a_{1,min}) audit, missing check reproduction, high-N_B direct
Poisson-chord streaming, impulsive moving-perturber 2D Cauchy scaling check, and exact
full-domain uncertainty / 95% CL upper-limit propagation for PC-001699.

Addresses Review Round 2 items 1 and 2:
  1. Deterministically decomposes all existing unstratified high-statistics streaming runs
     (revision_highstat_streaming.json & streaming_fix_results.json) into Stratum A
     (a_1 <= 2.5 a_{1,min}) vs Stratum B (a_1 > 2.5 a_{1,min}), directly measuring the
     empirical Stratum-B fraction near turnover (GC_Ter5 1e23 g, Dwarf 3.16e21 g,
     GC_47Tuc 3.16e22 g) and verifying 0 Stratum-B hits in all moderate/deep-tail runs.
  2. Executes and saves the two previously cited checks:
       - GC_47Tuc 3.16e22 g Stratum-B check with N_B = 50,000 (a_cut = 2.5).
       - GalCenter 1e23 g a_cut = 4.5 check (N_A = 200,000), decomposed into [1, 2.5]
         and (2.5, 4.5] to test consistency with a_cut = 2.5 directly.
  3. Computes the impulsive moving-perturber 2D Cauchy tidal-kick scale h_C^imp / h_C^stat,
     exact Stratum-A and Stratum-B importance-weight ratios (unweighted, a_1^{-7}, a_1^{-3.5},
     and M0 survivor mean weights), and 5-band orbit-0 angular-momentum deflection / ejection
     diagnostics across (1, 2.5], (2.5, 4.5], (4.5, 10], (10, 25], (25, inf).
  4. Runs dedicated high-N_B direct full-Stratum-B (a_1 > 2.5 a_{1,min}) exact Poisson-chord
     streaming across all 6 stratified targets using disjoint independent seeds, and propagates
     the resulting direct-MC Stratum-B bounds (zero tail-scaling assumptions) into all total
     ratios, uncertainties, and full-domain 95% CL upper limits.

Checkpoints atomically to stratum_b_audit.json in this script's directory after each step.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from numba import njit, prange, uint64

from physics_profiles import (
    G, C, M_SUN, PC, GYR, GEV_CM3_TO_KG_M3,
    make_star_models, interior_crossing_table,
    t_consumption_ns_max_sec, t_sink_subsonic_sec,
)
from baseline_holst2025 import _hurwitz_zeta_32_approx, _tidal_dL_vec
from kstar_production import (
    _rng_next, _rng_gauss, _rng_poisson, _rng_unit_vec, _sample_salpeter, _interp_tab,
)
from fix_streaming_respawn import _chord_exit_time, _sample_inward_star, _integrate_star_chord
from stratified_tail_streaming import kstar_streaming_stratified

HERE = Path(__file__).resolve().parent


def save_atomic(path: Path, data: dict) -> None:
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, indent=2))
    tmp.replace(path)


@njit
def _weight_stats_by_stratum(
    m_kg: float, M_star: float, R_star: float, rho_dm: float, sigma_dm: float,
    ln_lam: float, y_grid: np.ndarray, cde_grid: np.ndarray, n_mc: int, seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact importance-weight statistics across A=[1,2.5], B=(2.5,inf), B1=(2.5,4.5], B2=(4.5,10], B3=(10,inf)."""
    mu_NS = G * M_star
    dE_max = float(cde_grid[0]) * ln_lam * G * m_kg / R_star
    a1_min = mu_NS / (2.0 * dE_max)
    v_cap_max = math.sqrt(2.0 * dE_max)
    v_hi = min(8.0 * sigma_dm, 1.15 * v_cap_max)
    norm_v = math.sqrt(2.0 / math.pi) / (sigma_dm ** 3)
    cnt = np.zeros(5, dtype=np.int64)
    sw = np.zeros(5)
    swa7 = np.zeros(5); sa7 = np.zeros(5)
    swa35 = np.zeros(5); sa35 = np.zeros(5)
    c1_u = uint64(0x9E3779B97F4A7C15)
    seed_u = uint64(seed)
    for i in range(n_mc):
        st = seed_u + uint64(i) * c1_u
        st, u_v = _rng_next(st)
        v0 = v_hi * (u_v ** (1.0 / 3.0))
        if v0 <= 0.0:
            continue
        bc2 = R_star * R_star * (1.0 + 2.0 * mu_NS / (R_star * v0 * v0))
        st, y_b = _rng_next(st)
        b0 = math.sqrt(y_b * bc2)
        h0 = v0 * b0
        y_orb = min(1.0, (h0 * h0) / (2.0 * mu_NS * R_star))
        cde = _interp_tab(y_orb, y_grid, cde_grid)
        dE_spec = -cde * ln_lam * G * m_kg / R_star
        eps = 0.5 * v0 * v0 + dE_spec
        if eps >= 0.0:
            continue
        a = -mu_NS / (2.0 * eps)
        ar = a / a1_min
        w = (rho_dm / m_kg) * norm_v * math.exp(-0.5 * (v0 / sigma_dm) ** 2) * v0 * (math.pi * bc2) * (v_hi ** 3 / 3.0)
        a7 = ar ** (-7.0)
        a35 = ar ** (-3.5)
        if ar <= 2.5:
            cnt[0] += 1; sw[0] += w; swa7[0] += w * a7; sa7[0] += a7; swa35[0] += w * a35; sa35[0] += a35
        else:
            cnt[1] += 1; sw[1] += w; swa7[1] += w * a7; sa7[1] += a7; swa35[1] += w * a35; sa35[1] += a35
            if ar <= 4.5:
                k = 2
            elif ar <= 10.0:
                k = 3
            else:
                k = 4
            cnt[k] += 1; sw[k] += w; swa7[k] += w * a7; sa7[k] += a7; swa35[k] += w * a35; sa35[k] += a35
    return cnt, sw, swa7, sa7, swa35, sa35


@njit(parallel=True)
def _m0_weight_and_split(
    m_kg: float, M_star: float, R_star: float, rho_dm: float, sigma_dm: float,
    n_p_m3: float, t_age_s: float, ln_lam: float, y_grid: np.ndarray, cde_grid: np.ndarray,
    n_mc: int, seed: int,
) -> tuple[float, float, int, float, int, float, float]:
    """Check exact M0 Stratum-A vs Stratum-B rate split and survivor mean weights."""
    mu_NS = G * M_star
    dE_max = float(cde_grid[0]) * ln_lam * G * m_kg / R_star
    a1_min = mu_NS / (2.0 * dE_max)
    v_cap_max = math.sqrt(2.0 * dE_max)
    v_hi = min(8.0 * sigma_dm, 1.15 * v_cap_max)
    norm_v = math.sqrt(2.0 / math.pi) / (sigma_dm ** 3)
    Ef_spec = -mu_NS / (2.0 * R_star)
    L_NS = m_kg * math.sqrt(2.0 * mu_NS * R_star)
    four_pi_np_3 = (4.0 / 3.0) * math.pi * n_p_m3
    M_min_kg = 0.5 * M_SUN; M_max_kg = 10.0 * M_SUN; gamma_imf = 2.3
    wA = np.zeros(n_mc); cA = np.zeros(n_mc, dtype=np.int64)
    wB = np.zeros(n_mc); cB = np.zeros(n_mc, dtype=np.int64)
    wcap = np.zeros(n_mc); ccap = np.zeros(n_mc, dtype=np.int64)
    c1_u = uint64(0x9E3779B97F4A7C15)
    seed_u = uint64(seed)
    for i in prange(n_mc):
        st = seed_u + uint64(i) * c1_u
        st, u_v = _rng_next(st)
        v0 = v_hi * (u_v ** (1.0 / 3.0))
        if v0 <= 0.0:
            continue
        bc2 = R_star * R_star * (1.0 + 2.0 * mu_NS / (R_star * v0 * v0))
        st, y_b = _rng_next(st)
        b0 = math.sqrt(y_b * bc2)
        h0 = v0 * b0
        y_orb = min(1.0, (h0 * h0) / (2.0 * mu_NS * R_star))
        cde = _interp_tab(y_orb, y_grid, cde_grid)
        dE_spec = -cde * ln_lam * G * m_kg / R_star
        eps = 0.5 * v0 * v0 + dE_spec
        if eps >= 0.0:
            continue
        a = -mu_NS / (2.0 * eps)
        ar = a / a1_min
        w = (rho_dm / m_kg) * norm_v * math.exp(-0.5 * (v0 / sigma_dm) ** 2) * v0 * (math.pi * bc2) * (v_hi ** 3 / 3.0)
        wcap[i] = w; ccap[i] = 1
        dE_abs = -dE_spec
        pref_Tn = 2.0 * math.pi * mu_NS / ((2.0 * dE_abs) ** 1.5)
        T_nop = pref_Tn * (_hurwitz_zeta_32_approx(-eps / dE_abs) - _hurwitz_zeta_32_approx(-Ef_spec / dE_abs))
        if T_nop >= t_age_s:
            continue
        st, u_r = _rng_next(st)
        Rp = (-math.log(max(u_r, 1e-15)) / four_pi_np_3) ** (1.0 / 3.0)
        st, Mp = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)
        st, u_c = _rng_next(st); cos_psi = 2.0 * u_c - 1.0
        st, u_x = _rng_next(st); chi = 2.0 * math.pi * u_x
        e = math.sqrt(max(0.0, 1.0 + 2.0 * eps * h0 * h0 / (mu_NS * mu_NS)))
        dlx, dly, dlz = _tidal_dL_vec(a, e, m_kg, M_star, Mp, Rp, cos_psi, chi)
        L1 = m_kg * h0
        dL2 = dlx * dlx + dly * dly + dlz * dlz
        Lnew2 = dlx * dlx + dly * dly + (L1 + dlz) * (L1 + dlz)
        if dL2 < L1 * L1 and Lnew2 < L_NS * L_NS:
            if ar <= 2.5:
                wA[i] = w; cA[i] = 1
            else:
                wB[i] = w; cB[i] = 1
    wc = float(np.sum(wcap)) / max(int(np.sum(ccap)), 1)
    nA = int(np.sum(cA)); nB = int(np.sum(cB))
    rA = (float(np.sum(wA)) / max(nA, 1)) / wc
    rB = (float(np.sum(wB)) / max(nB, 1)) / wc
    return wc, rA, nA, rB, nB, float(np.sum(wA)) / n_mc, float(np.sum(wB)) / n_mc


@njit(parallel=True)
def _orb0_band_diagnostics(
    m_kg: float, M_star: float, R_star: float, sigma_dm: float, sigma_star: float,
    n_p_m3: float, ln_lam: float, y_grid: np.ndarray, cde_grid: np.ndarray,
    K_mean: float, n_mc: int, seed: int, a_lo: float, a_hi: float, max_chords: int = 20000,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Orbit-0 post-kick y_new and ejection diagnostics inside a_1 / a_{1,min} in (a_lo, a_hi]."""
    mu_NS = G * M_star
    dE_max = float(cde_grid[0]) * ln_lam * G * m_kg / R_star
    a1_min = mu_NS / (2.0 * dE_max)
    v_cap_max = math.sqrt(2.0 * dE_max)
    v_hi = min(8.0 * sigma_dm, 1.15 * v_cap_max)
    R_box = (3.0 * K_mean / (4.0 * math.pi * n_p_m3)) ** (1.0 / 3.0)
    flux_pref = math.sqrt(8.0 * math.pi) * n_p_m3 * R_box * R_box * sigma_star
    gl_x = np.array([
        -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
         0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363,
    ])
    gl_w = np.array([
        0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
        0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763,
    ])
    M_min_kg = 0.5 * M_SUN; M_max_kg = 10.0 * M_SUN; gamma_imf = 2.3
    y_new_arr = np.full(n_mc, -1.0)
    ej_arr = np.zeros(n_mc, dtype=np.int64)
    in_arr = np.zeros(n_mc, dtype=np.int64)
    c1_u = uint64(0x9E3779B97F4A7C15)
    seed_u = uint64(seed)
    for i in prange(n_mc):
        st = seed_u + uint64(i) * c1_u
        st, u_v = _rng_next(st)
        v0 = v_hi * (u_v ** (1.0 / 3.0))
        if v0 <= 0.0:
            continue
        bc2 = R_star * R_star * (1.0 + 2.0 * mu_NS / (R_star * v0 * v0))
        st, y_b = _rng_next(st)
        b0 = math.sqrt(y_b * bc2)
        h0 = v0 * b0
        y_orb = min(1.0, (h0 * h0) / (2.0 * mu_NS * R_star))
        cde = _interp_tab(y_orb, y_grid, cde_grid)
        dE_spec = -cde * ln_lam * G * m_kg / R_star
        eps = 0.5 * v0 * v0 + dE_spec
        if eps >= 0.0:
            continue
        a = -mu_NS / (2.0 * eps)
        ar = a / a1_min
        if ar <= a_lo or ar > a_hi:
            continue
        in_arr[i] = 1
        st, Px, Py, Pz = _rng_unit_vec(st)
        st, ux, uy, uz = _rng_unit_vec(st)
        udP = ux * Px + uy * Py + uz * Pz
        Wx, Wy, Wz = ux - udP * Px, uy - udP * Py, uz - udP * Pz
        wm = math.sqrt(max(Wx * Wx + Wy * Wy + Wz * Wz, 1e-30))
        Wx /= wm; Wy /= wm; Wz /= wm
        Qx = Wy * Pz - Wz * Py; Qy = Wz * Px - Wx * Pz; Qz = Wx * Py - Wy * Px
        hx, hy, hz = h0 * Wx, h0 * Wy, h0 * Wz
        hm2 = h0 * h0
        e = math.sqrt(max(0.0, 1.0 + 2.0 * eps * hm2 / (mu_NS * mu_NS)))
        P_orb = 2.0 * math.pi * math.sqrt(a * a * a / mu_NS)
        n_orb_f = math.sqrt(mu_NS / (a * a * a))
        sqe = math.sqrt(max(0.0, 1.0 - e * e))
        soft2 = (0.05 * a) ** 2
        dhx = 0.0; dhy = 0.0; dhz = 0.0; deps = 0.0
        st, K_live = _rng_poisson(st, K_mean)
        for j in range(K_live):
            st, ur = _rng_next(st); rj = R_box * (ur ** (1.0 / 3.0))
            st, dx, dy, dz = _rng_unit_vec(st)
            st, gx = _rng_gauss(st); st, gy = _rng_gauss(st); st, gz = _rng_gauss(st)
            st, sm = _sample_salpeter(st, M_min_kg, M_max_kg, gamma_imf)
            dt_ex = _chord_exit_time(rj * dx, rj * dy, rj * dz, sigma_star * gx, sigma_star * gy, sigma_star * gz, R_box)
            t1 = P_orb if dt_ex > P_orb else dt_ex
            d1, d2, d3, de = _integrate_star_chord(
                rj * dx, rj * dy, rj * dz, sigma_star * gx, sigma_star * gy, sigma_star * gz, G * sm,
                0.0, t1, a, e, sqe, n_orb_f, mu_NS, Px, Py, Pz, Qx, Qy, Qz, soft2, 0.25, 48, gl_x, gl_w,
            )
            dhx += d1; dhy += d2; dhz += d3; deps += de
        lam_in = flux_pref * P_orb
        if lam_in > float(max_chords):
            K_in = max_chords
        else:
            st, K_in = _rng_poisson(st, lam_in)
        for j in range(K_in):
            st, u_t = _rng_next(st); te = u_t * P_orb
            st, xj, yj, zj, vxj, vyj, vzj, mj = _sample_inward_star(st, R_box, sigma_star, M_min_kg, M_max_kg, gamma_imf)
            dt_ex = _chord_exit_time(xj, yj, zj, vxj, vyj, vzj, R_box)
            t1 = P_orb if (te + dt_ex) > P_orb else (te + dt_ex)
            d1, d2, d3, de = _integrate_star_chord(
                xj, yj, zj, vxj, vyj, vzj, G * mj,
                te, t1, a, e, sqe, n_orb_f, mu_NS, Px, Py, Pz, Qx, Qy, Qz, soft2, 0.25, 48, gl_x, gl_w,
            )
            dhx += d1; dhy += d2; dhz += d3; deps += de
        hx += dhx; hy += dhy; hz += dhz; eps += deps
        if eps >= 0.0:
            ej_arr[i] = 1
        else:
            y_new_arr[i] = (hx * hx + hy * hy + hz * hz) / (2.0 * mu_NS * R_star)
    return in_arr, ej_arr, y_new_arr


def _impulsive_cauchy_ratio() -> dict:
    """Exact Monte Carlo evaluation of E[|g_imp|] and h_C^imp / h_C^stat for straight-line
    Spitzer quadrupole impulses from an isotropic homogeneous 3D Poisson stream of moving stars."""
    rng = np.random.default_rng(20261231)
    N = 2_000_000
    cz = 2.0 * rng.random(N) - 1.0
    sz = np.sqrt(1.0 - cz * cz)
    phi = 2.0 * math.pi * rng.random(N)
    vx, vy, vz = sz * np.cos(phi), sz * np.sin(phi), cz
    mask = np.abs(vx) < 0.9
    e1x = np.where(mask, 0.0, vz)
    e1y = np.where(mask, -vz, 0.0)
    e1z = np.where(mask, vy, -vx)
    n1 = np.sqrt(e1x * e1x + e1y * e1y + e1z * e1z)
    e1x /= n1; e1y /= n1; e1z /= n1
    e2x = vy * e1z - vz * e1y
    e2y = vz * e1x - vx * e1z
    e2z = vx * e1y - vy * e1x
    psi = 2.0 * math.pi * rng.random(N)
    cp, sp = np.cos(psi), np.sin(psi)
    bx = cp * e1x + sp * e2x
    by = cp * e1y + sp * e2y
    bz = cp * e1z + sp * e2z
    gy = -(2.0 * bx * bz + vx * vz)
    gz = (2.0 * bx * by + vx * vy)
    gmag = np.sqrt(gy * gy + gz * gz)
    Eg = float(np.mean(gmag))
    Eg_se = float(np.std(gmag) / math.sqrt(N))
    ratio = 1.5 * Eg
    return {
        "N_mc_angles": N,
        "E_abs_g_imp": Eg,
        "E_abs_g_imp_se": Eg_se,
        "hC_imp_over_hC_stat": ratio,
        "surv_imp_over_stat_small_u": 1.0 / (ratio * ratio),
    }


def main() -> None:
    t0 = time.time()
    resume = "--resume" in sys.argv
    out_path = HERE / "stratum_b_audit.json"
    rhigh = json.loads((HERE / "revision_highstat_streaming.json").read_text())
    strat = json.loads((HERE / "stratified_tail_streaming.json").read_text())
    sfix = json.loads((HERE / "streaming_fix_results.json").read_text())
    kstar = json.loads((HERE / "kstar_results.json").read_text())

    models = make_star_models()
    ns = models["NS_uniform_HGS25"]
    tab_ns = interior_crossing_table(ns, 120)
    c_arr = lambda t, k: np.ascontiguousarray(t[k])
    y_u = c_arr(tab_ns, "y")
    cde_u = c_arr(tab_ns, "c_de_const_v")
    doi_u = c_arr(tab_ns, "domega_int")
    dog_u = c_arr(tab_ns, "domega_gr")
    rho1 = GEV_CM3_TO_KG_M3
    t_age = 10.0 * GYR

    m0_lookup = {}
    for e, rows in rhigh["M0_highN"].items():
        for x in rows:
            m0_lookup[(e, round(math.log10(x["m_g"]), 2))] = x

    rh_lookup = {}
    for e, rows in rhigh["streaming_highN"].items():
        for x in rows:
            rh_lookup[(e, round(math.log10(x["m_g"]), 2))] = x

    sfix_lookup = {}
    for e, rows in sfix.get("ns_streaming", {}).items():
        for x in rows:
            sfix_lookup[(e, round(math.log10(x["m_g"]), 2))] = x

    strat_lookup = {(x["env"], round(math.log10(x["m_g"]), 2)): x for x in strat["rows"]}

    if resume and out_path.exists():
        res = json.loads(out_path.read_text())
        res.setdefault("high_NB_runs", {})
        res.setdefault("extra_deep_tail", {})
        print("Resuming from existing stratum_b_audit.json...", flush=True)
    else:
        res = {
            "a_cut": 2.5,
            "unstratified_decomposition": {},
            "cited_checks": {},
            "analytic_and_orb0_scaling": {},
            "high_NB_runs": {},
            "extra_deep_tail": {},
            "propagated_summary": [],
        }

    # =========================================================================
    # PART 1: Exact Stratum-A vs Stratum-B decomposition of existing unstratified runs
    # =========================================================================
    print("=== PART 1: Exact Stratum-A / Stratum-B Decomposition of Existing Unstratified Runs ===", flush=True)
    decomp_specs = [
        # (key, source, env, sdm, sst, npm3, m_g, K_mean, n_mc, seed, ref_gamma, ref_hits)
        ("rhigh_GC_Ter5_1e23", "revision_highstat_streaming.json", "GC_Ter5_np1e5_s15", 15e3, 15e3, 1e5 / PC ** 3, 1e23, 20.0, 100000, 82001),
        ("rhigh_Dwarf_3.16e21", "revision_highstat_streaming.json", "Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 3.16227766e21, 20.0, 100000, 81001),
        ("rhigh_GC_47Tuc_3.16e22", "revision_highstat_streaming.json", "GC_47Tuc_np1e4_s10", 10e3, 10e3, 1e4 / PC ** 3, 3.16227766e22, 20.0, 160000, 83001),
        ("rhigh_GalCenter_1e23", "revision_highstat_streaming.json", "GalCenter_np1e6_s150", 150e3, 150e3, 1e6 / PC ** 3, 1e23, 15.0, 50000, 88001),
        ("rhigh_MW_disk_star30_1e21", "revision_highstat_streaming.json", "MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3, 1e21, 15.0, 80000, 89001),
        ("rhigh_MW_disk_hgs_sig150_1e21", "revision_highstat_streaming.json", "MW_disk_hgs_sig150", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, 1e21, 10.0, 30000, 90001),
        ("sfix_MW_disk_star30_1e21", "streaming_fix_results.json", "MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3, 1e21, 15.0, 20000, 55001),
        ("sfix_MW_disk_hgs_sig150_1e21", "streaming_fix_results.json", "MW_disk_hgs_sig150", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, 1e21, 10.0, 10000, 55001),
    ]
    for key, src, ename, sdm, sst, npm3, mg, Km, nmc, seed in decomp_specs:
        if resume and key in res["unstratified_decomposition"]:
            continue
        t1 = time.time()
        m_kg = mg * 1e-3
        ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
        rA = kstar_streaming_stratified(
            m_kg, ns.mass, ns.radius, rho1, sdm, sst, npm3, t_age, ts, tc, 16.0, 1.0,
            y_u, cde_u, doi_u, dog_u, Km, nmc, seed, 1, 2.5,
        )
        kl = round(math.log10(mg), 2)
        if src == "revision_highstat_streaming.json":
            ref_row = rh_lookup[(ename, kl)]
            ref_g = ref_row["Gamma_stream"]
            ref_s = ref_row["sigma_stream"]
            ref_h = ref_row["n_mrg_hits"]
            gB_imp = max(0.0, ref_g - rA[1])
            hB_imp = ref_h - rA[5]
        else:
            ref_row = sfix_lookup[(ename, kl)]
            ref_g = ref_row["Gamma_stream"]
            ref_s = ref_row["sigma_stream"]
            # sfix was logged to 3 sig figs; verify match within 1%
            rel_diff = abs(rA[1] - ref_g) / max(ref_g, 1e-99)
            ref_h = rA[5] if rel_diff < 0.01 else None
            gB_imp = 0.0 if rel_diff < 0.01 else max(0.0, ref_g - rA[1])
            hB_imp = 0 if rel_diff < 0.01 else -1
        rec = {
            "source": src, "env": ename, "m_g": mg, "K_mean": Km, "n_mc": nmc, "seed": seed,
            "Gamma_unstrat": ref_g, "sigma_unstrat": ref_s, "hits_unstrat": ref_h,
            "Gamma_A": rA[1], "sigma_A": rA[2], "hits_A": rA[5],
            "Gamma_B_inferred": gB_imp, "hits_B_inferred": hB_imp,
            "B_fraction_of_unstrat": (gB_imp / ref_g) if ref_g > 0 else 0.0,
            "dt_s": time.time() - t1,
        }
        res["unstratified_decomposition"][key] = rec
        print(
            f"  {key:30s} N={nmc:6d}: A_hits={rA[5]:4d}/{str(ref_h):>4s} B_hits={hB_imp:2d} | "
            f"G_A={rA[1]:.5e} vs unstrat={ref_g:.5e} | B_frac={100*rec['B_fraction_of_unstrat']:.3f}% ({rec['dt_s']:.1f}s)",
            flush=True,
        )
    # Trivially zero-hit unstratified runs (0 total hits => 0 Stratum-A hits and 0 Stratum-B hits)
    for key, src, ename, mg, nmc, seed in [
        ("rhigh_GC_M4_1e22", "revision_highstat_streaming.json", "GC_M4_np1e3_s5", 1e22, 60000, 84001),
        ("rhigh_GC_Ter5_3.16e22", "revision_highstat_streaming.json", "GC_Ter5_np1e5_s15", 3.16227766e22, 60000, 85001),
        ("rhigh_Dwarf_1e21", "revision_highstat_streaming.json", "Dwarf_np1", 1e21, 60000, 86001),
        ("rhigh_GC_47Tuc_1e22", "revision_highstat_streaming.json", "GC_47Tuc_np1e4_s10", 1e22, 60000, 87001),
        ("sfix_GC_M4_1e22", "streaming_fix_results.json", "GC_M4_np1e3_s5", 1e22, 20000, 55001),
        ("sfix_Dwarf_1e21", "streaming_fix_results.json", "Dwarf_np1", 1e21, 20000, 55001),
    ]:
        res["unstratified_decomposition"][key] = {
            "source": src, "env": ename, "m_g": mg, "n_mc": nmc, "seed": seed,
            "Gamma_unstrat": 0.0, "sigma_unstrat": 0.0, "hits_unstrat": 0,
            "Gamma_A": 0.0, "sigma_A": 0.0, "hits_A": 0,
            "Gamma_B_inferred": 0.0, "hits_B_inferred": 0,
            "B_fraction_of_unstrat": 0.0, "dt_s": 0.0,
        }
    save_atomic(out_path, res)

    # =========================================================================
    # PART 2: Previously cited checks (N_B = 50k on 47Tuc 3.16e22g, a_cut = 4.5 on GalCenter 1e23g)
    # =========================================================================
    print("\n=== PART 2: Reproducing and Saving Cited Checks (N_B=50k 47Tuc, a_cut=4.5 GalCenter) ===", flush=True)
    # 2a. GC_47Tuc 3.16e22 g: N_B = 50,000 at a_cut = 2.5
    if not (resume and "GC_47Tuc_3.16e22g_NB50k" in res["cited_checks"]):
        mg = 3.16227766e22; m_kg = mg * 1e-3
        ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
        t1 = time.time()
        rB50 = kstar_streaming_stratified(
            m_kg, ns.mass, ns.radius, rho1, 10e3, 10e3, 1e4 / PC ** 3, t_age, ts, tc, 16.0, 1.0,
            y_u, cde_u, doi_u, dog_u, 20.0, 50000, 610002, 2, 2.5,
        )
        dt50 = time.time() - t1
        ref47 = rh_lookup[("GC_47Tuc_np1e4_s10", 22.5)]
        wcap47 = ref47["Gamma_cap"] * ref47["n_mc"] / ref47["n_cap_hits"]
        nb_tot_47 = 160000 + 10000 + 50000
        ul95_B_47_50k = (2.995732273553991 / 50000) * wcap47
        ul95_B_47_comb = (2.995732273553991 / nb_tot_47) * wcap47
        res["cited_checks"]["GC_47Tuc_3.16e22g_NB50k"] = {
            "env": "GC_47Tuc_np1e4_s10", "m_g": mg, "K_mean": 20.0, "a_cut": 2.5,
            "N_B": 50000, "seed": 610002, "hits_B": rB50[5], "Gamma_B": rB50[1], "sigma_B": rB50[2],
            "K_end_B": rB50[4], "n_strat_cap_B": rB50[6], "dt_s": dt50,
            "gamma_B_ul95_50k_wcap": ul95_B_47_50k,
            "ratio_B_ul95_to_unstrat_50k": ul95_B_47_50k / ref47["Gamma_stream"],
            "N_B_combined_with_unstrat160k_and_val10k": nb_tot_47,
            "hits_B_combined": rB50[5],
            "gamma_B_ul95_combined_wcap": ul95_B_47_comb,
            "ratio_B_ul95_to_unstrat_combined": ul95_B_47_comb / ref47["Gamma_stream"],
        }
        print(
            f"  47Tuc 3.16e22g N_B=50k: hits_B={rB50[5]} K_end_B={rB50[4]:.2f} ({dt50:.1f}s) | "
            f"UL95_50k={ul95_B_47_50k:.2e} ({100*ul95_B_47_50k/ref47['Gamma_stream']:.1f}% of stream) | "
            f"combined 220k UL95={ul95_B_47_comb:.2e} ({100*ul95_B_47_comb/ref47['Gamma_stream']:.2f}% of stream)",
            flush=True,
        )
        save_atomic(out_path, res)

    # 2b. GalCenter 1e23 g: a_cut = 4.5 check (N_A = 200,000, seed = 610003) + same-seed [1, 2.5] split
    if not (resume and "GalCenter_1e23g_acut4.5" in res["cited_checks"]):
        mg = 1e23; m_kg = mg * 1e-3
        ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
        t1 = time.time()
        rA45 = kstar_streaming_stratified(
            m_kg, ns.mass, ns.radius, rho1, 150e3, 150e3, 1e6 / PC ** 3, t_age, ts, tc, 16.0, 1.0,
            y_u, cde_u, doi_u, dog_u, 15.0, 200000, 610003, 1, 4.5,
        )
        dt45 = time.time() - t1
        t2 = time.time()
        rA25_same = kstar_streaming_stratified(
            m_kg, ns.mass, ns.radius, rho1, 150e3, 150e3, 1e6 / PC ** 3, t_age, ts, tc, 16.0, 1.0,
            y_u, cde_u, doi_u, dog_u, 15.0, 200000, 610003, 1, 2.5,
        )
        dt25 = time.time() - t2
        ref_gc = strat_lookup[("GalCenter_np1e6_s150", 23.0)]
        m0_gc = m0_lookup[("GalCenter_np1e6_s150", 23.0)]
        z_gc_45_vs_25 = (rA45[1] - ref_gc["Gamma_A"]) / math.sqrt(rA45[2] ** 2 + ref_gc["sigma_A"] ** 2)
        hits_25_45 = rA45[5] - rA25_same[5]
        g_25_45 = max(0.0, rA45[1] - rA25_same[1])
        res["cited_checks"]["GalCenter_1e23g_acut4.5"] = {
            "env": "GalCenter_np1e6_s150", "m_g": mg, "K_mean": 15.0, "a_cut": 4.5,
            "N_A": 200000, "seed": 610003,
            "hits_le_4.5": rA45[5], "Gamma_le_4.5": rA45[1], "sigma_le_4.5": rA45[2], "K_end_le_4.5": rA45[4],
            "hits_le_2.5_same_seed": rA25_same[5], "Gamma_le_2.5_same_seed": rA25_same[1], "sigma_le_2.5_same_seed": rA25_same[2],
            "hits_in_2.5_to_4.5": hits_25_45, "Gamma_in_2.5_to_4.5": g_25_45,
            "ratio_le_4.5_to_M0_2M": rA45[1] / m0_gc["Gamma_M0"],
            "ratio_se_le_4.5_to_M0_2M": (rA45[1] / m0_gc["Gamma_M0"]) * math.sqrt((rA45[2] / max(rA45[1], 1e-99)) ** 2 + (m0_gc["sigma_M0"] / m0_gc["Gamma_M0"]) ** 2) if rA45[1] > 0 else None,
            "ref_acut2.5_N350k_Gamma": ref_gc["Gamma_A"], "ref_acut2.5_N350k_sigma": ref_gc["sigma_A"],
            "z_diff_acut4.5_vs_acut2.5_N350k": z_gc_45_vs_25,
            "dt_acut4.5_s": dt45, "dt_same_seed_2.5_s": dt25,
        }
        print(
            f"  GalCenter 1e23g a_cut=4.5 (N=200k): hits<=4.5={rA45[5]} (<=2.5:{rA25_same[5]}, (2.5,4.5]:{hits_25_45}) | "
            f"G={rA45[1]:.3e}±{rA45[2]:.1e} ({rA45[1]/m0_gc['Gamma_M0']:.4f}xM0) vs 350k ref={ref_gc['Gamma_A']:.3e}±{ref_gc['sigma_A']:.1e} | "
            f"z={z_gc_45_vs_25:+.2f} (K_end={rA45[4]:.2f}, dt={dt45+dt25:.1f}s)",
            flush=True,
        )
        save_atomic(out_path, res)

    # =========================================================================
    # PART 3: Impulsive moving-perturber 2D Cauchy scale, weight ratios, & 5-band orb-0 audit
    # =========================================================================
    print("\n=== PART 3: Impulsive 2D Cauchy Scale, Stratum Weight Ratios, & 5-Band Orb-0 Scaling ===", flush=True)
    if resume and "weight_ratios" in res["analytic_and_orb0_scaling"] and "orb0_band_diagnostics" in res["analytic_and_orb0_scaling"]:
        w_dict = res["analytic_and_orb0_scaling"]["weight_ratios"]
        print("  (Using cached Part 3 results from stratum_b_audit.json)", flush=True)
    else:
        res["analytic_and_orb0_scaling"]["impulsive_cauchy"] = _impulsive_cauchy_ratio()
        ic = res["analytic_and_orb0_scaling"]["impulsive_cauchy"]
        print(f"  Impulsive 2D Cauchy: E[|g_imp|]={ic['E_abs_g_imp']:.6f}±{ic['E_abs_g_imp_se']:.6f}, h_C^imp/h_C^stat={ic['hC_imp_over_hC_stat']:.6f}", flush=True)

        weight_specs = [
            ("MW_disk_star30", 5e-4 * C, 0.14 / PC ** 3, 1e21),
            ("GalCenter_np1e6_s150", 150e3, 1e6 / PC ** 3, 1e23),
            ("MW_disk_hgs_sig150", 5e-4 * C, 0.14 / PC ** 3, 1e21),
            ("GC_M4_np1e3_s5", 5e3, 1e3 / PC ** 3, 1e22),
            ("GC_Ter5_np1e5_s15", 15e3, 1e5 / PC ** 3, 3.16227766e22),
            ("Dwarf_np1", 3e-5 * C, 1.0 / PC ** 3, 1e21),
            ("GC_47Tuc_np1e4_s10", 10e3, 1e4 / PC ** 3, 1e22),
        ]
        w_dict = {}
        for ename, sdm, npm3, mg in weight_specs:
            m_kg = mg * 1e-3
            cnt, sw, swa7, sa7, swa35, sa35 = _weight_stats_by_stratum(
                m_kg, ns.mass, ns.radius, rho1, sdm, 16.0, y_u, cde_u, 500000, 615001,
            )
            wcap = float((sw[0] + sw[1]) / (cnt[0] + cnt[1]))
            wc_m0, rA_m0, nA_m0, rB_m0, nB_m0, gA_m0, gB_m0 = _m0_weight_and_split(
                m_kg, ns.mass, ns.radius, rho1, sdm, npm3, t_age, 16.0, y_u, cde_u, 1_000_000, 615002,
            )
            key_w = f"{ename}_{mg:.2e}"
            w_dict[key_w] = {
                "env": ename, "m_g": mg, "w_bar_cap": wcap,
                "A_w_bar_over_wcap": float((sw[0] / cnt[0]) / wcap),
                "A_w_a7_over_wcap": float((swa7[0] / sa7[0]) / wcap),
                "A_w_a35_over_wcap": float((swa35[0] / sa35[0]) / wcap),
                "A_w_M0_over_wcap": rA_m0,
                "B_w_bar_over_wcap": float((sw[1] / cnt[1]) / wcap),
                "B_w_a7_over_wcap": float((swa7[1] / sa7[1]) / wcap),
                "B_w_a35_over_wcap": float((swa35[1] / sa35[1]) / wcap),
                "B_w_M0_over_wcap": rB_m0,
                "frac_cap_B": float(cnt[1] / (cnt[0] + cnt[1])),
                "frac_a7_B_over_A": float(swa7[1] / swa7[0]),
                "frac_a35_B_over_A": float(swa35[1] / swa35[0]),
                "M0_B_frac_of_tot": gB_m0 / max(gA_m0 + gB_m0, 1e-99),
            }
            print(
                f"  [weights] {ename:20s} m={mg:.2e}: w_B/w_cap(unw/a35/a7/M0)="
                f"{w_dict[key_w]['B_w_bar_over_wcap']:.3f}/{w_dict[key_w]['B_w_a35_over_wcap']:.3f}/"
                f"{w_dict[key_w]['B_w_a7_over_wcap']:.3f}/{rB_m0:.3f} | frac_a7(B/A)={w_dict[key_w]['frac_a7_B_over_A']:.5f}",
                flush=True,
            )
        res["analytic_and_orb0_scaling"]["weight_ratios"] = w_dict

        orb0_out = {}
        for label, sdm, sst, npm3, mg, Km, nmc_b in [
            ("GalCenter_1e23g", 150e3, 150e3, 1e6 / PC ** 3, 1e23, 15.0, 4000),
            ("MW_disk_star30_1e21g", 5e-4 * C, 30e3, 0.14 / PC ** 3, 1e21, 15.0, 2000),
        ]:
            bands = []
            for alo, ahi in [(1.0, 2.5), (2.5, 4.5), (4.5, 10.0), (10.0, 25.0), (25.0, 1e9)]:
                t1 = time.time()
                ina, eja, yn = _orb0_band_diagnostics(
                    mg * 1e-3, ns.mass, ns.radius, sdm, sst, npm3, 16.0, y_u, cde_u, Km, nmc_b, 616001, alo, ahi,
                )
                n_in = int(ina.sum()); n_ej = int(eja.sum())
                bnd = yn[(ina == 1) & (eja == 0)]
                b_rec = {
                    "a_lo": alo, "a_hi": ahi if ahi < 1e8 else "inf", "n_mc": nmc_b,
                    "n_in_band": n_in, "n_ejected_orb0": n_ej, "frac_ejected_orb0": n_ej / max(n_in, 1),
                    "n_y_lt_1000": int(np.sum(bnd < 1000.0)), "n_y_lt_10": int(np.sum(bnd < 10.0)),
                    "median_y_new_bound": float(np.median(bnd)) if len(bnd) > 0 else None,
                    "min_y_new_bound": float(np.min(bnd)) if len(bnd) > 0 else None,
                    "dt_s": time.time() - t1,
                }
                bands.append(b_rec)
                print(
                    f"  [orb0 {label}] ({alo:4.1f}, {str(b_rec['a_hi']):>4s}]: n_in={n_in:4d} ej={100*b_rec['frac_ejected_orb0']:4.1f}% "
                    f"y<1000:{b_rec['n_y_lt_1000']:3d} y<10:{b_rec['n_y_lt_10']:2d} | med_y={b_rec['median_y_new_bound']:.2e} min_y={b_rec['min_y_new_bound']:.2e}",
                    flush=True,
                )
            orb0_out[label] = bands
        res["analytic_and_orb0_scaling"]["orb0_band_diagnostics"] = orb0_out
        save_atomic(out_path, res)

    # =========================================================================
    # PART 4: High-N_B Direct Full-Stratum-B (a_1 > 2.5 a_{1,min}) Exact Streaming
    # =========================================================================
    print("\n=== PART 4: Dedicated High-N_B Direct Full-Stratum-B (a_1 > 2.5 a_{1,min}) Streaming ===", flush=True)
    nb_targets = [
        # (env, sdm, sst, npm3, m_g, K_mean, N_B_new, seed_B)
        ("GC_M4_np1e3_s5", 5e3, 5e3, 1e3 / PC ** 3, 1e22, 20.0, 170000, 620002),
        ("GC_Ter5_np1e5_s15", 15e3, 15e3, 1e5 / PC ** 3, 3.16227766e22, 20.0, 110000, 630002),
        ("Dwarf_np1", 3e-5 * C, 3e-5 * C, 1.0 / PC ** 3, 1e21, 20.0, 55000, 640002),
        ("GalCenter_np1e6_s150", 150e3, 150e3, 1e6 / PC ** 3, 1e23, 15.0, 45000, 650002),
        ("MW_disk_star30", 5e-4 * C, 30e3, 0.14 / PC ** 3, 1e21, 15.0, 25000, 660002),
        ("MW_disk_hgs_sig150", 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, 1e21, 10.0, 13000, 670002),
    ]
    for ename, sdm, sst, npm3, mg, Km, NB_new, sB in nb_targets:
        key_b = f"{ename}_{mg:.2e}"
        if resume and key_b in res["high_NB_runs"]:
            continue
        m_kg = mg * 1e-3
        ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
        t1 = time.time()
        rB = kstar_streaming_stratified(
            m_kg, ns.mass, ns.radius, rho1, sdm, sst, npm3, t_age, ts, tc, 16.0, 1.0,
            y_u, cde_u, doi_u, dog_u, Km, NB_new, sB, 2, 2.5,
        )
        dtB = time.time() - t1
        res["high_NB_runs"][key_b] = {
            "env": ename, "m_g": mg, "K_mean": Km, "a_cut": 2.5,
            "N_B_new": NB_new, "seed": sB,
            "hits_B_new": rB[5], "Gamma_B_new": rB[1], "sigma_B_new": rB[2],
            "K_end_B": rB[4], "n_strat_cap_B": rB[6], "dt_s": dtB,
        }
        print(
            f"  [high-NB] {ename:20s} m={mg:.2e} N_B_new={NB_new:6d}: hits_B={rB[5]:2d} "
            f"G_B={rB[1]:.3e}±{rB[2]:.1e} K_end_B={rB[4]:.2f} dt={dtB:.1f}s (total {time.time()-t0:.0f}s)",
            flush=True,
        )
        save_atomic(out_path, res)

    # Extra high-N_B extension on MW_disk_hgs_sig150 1e21 g (+20k) and full stratified audit on GC_47Tuc 1e22 g (N_A=300k, N_B=100k)
    if not (resume and "MW_disk_hgs_sig150_1.00e+21_ext" in res["extra_deep_tail"]):
        m_kg = 1e21 * 1e-3; ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
        t1 = time.time()
        rB_mw = kstar_streaming_stratified(
            m_kg, ns.mass, ns.radius, rho1, 5e-4 * C, 5e-4 * C, 0.14 / PC ** 3, t_age, ts, tc, 16.0, 1.0,
            y_u, cde_u, doi_u, dog_u, 10.0, 20000, 670003, 2, 2.5,
        )
        dt_mw = time.time() - t1
        res["extra_deep_tail"]["MW_disk_hgs_sig150_1.00e+21_ext"] = {
            "env": "MW_disk_hgs_sig150", "m_g": 1e21, "K_mean": 10.0, "a_cut": 2.5,
            "N_B_new": 20000, "seed": 670003,
            "hits_B_new": rB_mw[5], "Gamma_B_new": rB_mw[1], "sigma_B_new": rB_mw[2],
            "K_end_B": rB_mw[4], "n_strat_cap_B": rB_mw[6], "dt_s": dt_mw,
        }
        print(f"  [high-NB ext] MW_disk_hgs_sig150 1e21g +20k: hits_B={rB_mw[5]} K_end_B={rB_mw[4]:.2f} dt={dt_mw:.1f}s", flush=True)
        save_atomic(out_path, res)

    if not (resume and "GC_47Tuc_1.00e+22_strat" in res["extra_deep_tail"]):
        m_kg = 1e22 * 1e-3; ts = t_sink_subsonic_sec(ns, m_kg, True); tc = t_consumption_ns_max_sec(m_kg)
        t1 = time.time()
        rA47 = kstar_streaming_stratified(
            m_kg, ns.mass, ns.radius, rho1, 10e3, 10e3, 1e4 / PC ** 3, t_age, ts, tc, 16.0, 1.0,
            y_u, cde_u, doi_u, dog_u, 20.0, 300000, 680001, 1, 2.5,
        )
        dtA47 = time.time() - t1
        t2 = time.time()
        rB47 = kstar_streaming_stratified(
            m_kg, ns.mass, ns.radius, rho1, 10e3, 10e3, 1e4 / PC ** 3, t_age, ts, tc, 16.0, 1.0,
            y_u, cde_u, doi_u, dog_u, 20.0, 100000, 680002, 2, 2.5,
        )
        dtB47 = time.time() - t2
        res["extra_deep_tail"]["GC_47Tuc_1.00e+22_strat"] = {
            "env": "GC_47Tuc_np1e4_s10", "m_g": 1e22, "K_mean": 20.0, "a_cut": 2.5,
            "N_A": 300000, "seed_A": 680001, "hits_A": rA47[5], "Gamma_A": rA47[1], "sigma_A": rA47[2], "K_end_A": rA47[4], "dt_A_s": dtA47,
            "N_B": 100000, "seed_B": 680002, "hits_B": rB47[5], "Gamma_B": rB47[1], "sigma_B": rB47[2], "K_end_B": rB47[4], "dt_B_s": dtB47,
        }
        print(
            f"  [deep-tail 47Tuc 1e22g] N_A=300k hA={rA47[5]} (K={rA47[4]:.2f}, {dtA47:.1f}s) | "
            f"N_B=100k hB={rB47[5]} (K={rB47[4]:.2f}, {dtB47:.1f}s)",
            flush=True,
        )
        save_atomic(out_path, res)

    # =========================================================================
    # PART 5: Exact Pooling & Full-Domain Uncertainty / 95% CL Upper-Limit Propagation
    # =========================================================================
    print("\n=== PART 5: Full-Domain Propagated Summary (Stratum A + Direct-MC Stratum B) ===", flush=True)
    # Pool all independent verified runs per target!
    # Mapping from (env, log10m) to list of verified unstratified keys in unstratified_decomposition
    unstrat_map = {
        ("MW_disk_star30", 21.0): ["rhigh_MW_disk_star30_1e21", "sfix_MW_disk_star30_1e21"],
        ("GalCenter_np1e6_s150", 23.0): ["rhigh_GalCenter_1e23"],
        ("MW_disk_hgs_sig150", 21.0): ["rhigh_MW_disk_hgs_sig150_1e21", "sfix_MW_disk_hgs_sig150_1e21"],
        ("GC_M4_np1e3_s5", 22.0): ["rhigh_GC_M4_1e22", "sfix_GC_M4_1e22"],
        ("GC_Ter5_np1e5_s15", 22.5): ["rhigh_GC_Ter5_3.16e22"],
        ("Dwarf_np1", 21.0): ["rhigh_Dwarf_1e21", "sfix_Dwarf_1e21"],
    }

    ln20 = 2.995732273553991
    summary_rows = []
    for ename, sdm, sst, npm3, mg, Km, NB_new, sB in nb_targets:
        kl = round(math.log10(mg), 2)
        mp = kstar["envs"][ename]["m_pert_Eq29_g"]
        m0 = m0_lookup[(ename, kl)]
        g0, s0 = m0["Gamma_M0"], m0["sigma_M0"]
        rh_row = rh_lookup[(ename, kl)]
        st_row = strat_lookup[(ename, kl)]
        hb_row = res["high_NB_runs"][f"{ename}_{mg:.2e}"]
        w_rec = w_dict[f"{ename}_{mg:.2e}"]
        wcap = w_rec["w_bar_cap"]
        w_p7_A = wcap * rh_row["w_p7_over_cap"]  # conservative 1D p=7 factor (~2.30 w_cap, exceeds exact 2D 2.11 w_cap)
        w_B_a7 = wcap * w_rec["B_w_a7_over_wcap"]  # exact 2D a_1^-7 factor (~0.93 w_cap)
        w_B_cons = wcap * 1.0  # strictly exceeds unweighted (0.80), a^-3.5 (0.90), a^-7 (0.93), and M0 (0.92-0.97)

        # Pool Stratum A across stratified_tail_streaming.json + verified unstratified decompositions
        # (and for GalCenter 1e23g also note the independent N=200k a_cut=4.5 check separately)
        A_runs = [(st_row["N_A"], st_row["Gamma_A"], st_row["sigma_A"], st_row["hits_A"])]
        B_runs = [
            (st_row["N_B"], st_row["Gamma_B"], st_row["sigma_B"], st_row["hits_B"]),
            (hb_row["N_B_new"], hb_row["Gamma_B_new"], hb_row["sigma_B_new"], hb_row["hits_B_new"]),
        ]
        if ename == "MW_disk_hgs_sig150" and kl == 21.0 and "MW_disk_hgs_sig150_1.00e+21_ext" in res["extra_deep_tail"]:
            ext_mw = res["extra_deep_tail"]["MW_disk_hgs_sig150_1.00e+21_ext"]
            B_runs.append((ext_mw["N_B_new"], ext_mw["Gamma_B_new"], ext_mw["sigma_B_new"], ext_mw["hits_B_new"]))
        for uk in unstrat_map[(ename, kl)]:
            ud = res["unstratified_decomposition"][uk]
            A_runs.append((ud["n_mc"], ud["Gamma_A"], ud["sigma_A"], ud["hits_A"]))
            # Only include in B_runs if hits_B_inferred == 0 (exact verification)
            if ud["hits_B_inferred"] == 0:
                B_runs.append((ud["n_mc"], 0.0, 0.0, 0))
            elif ud["hits_B_inferred"] > 0:
                # Shouldn't happen for these 6 targets, handle generally if it ever did
                B_runs.append((ud["n_mc"], ud["Gamma_B_inferred"], ud["Gamma_B_inferred"], ud["hits_B_inferred"]))

        NA_tot = sum(x[0] for x in A_runs)
        hA_tot = sum(x[3] for x in A_runs)
        # Sample-size-weighted unbiased pooling of means & variances across independent runs
        gA_pool = sum(x[0] * x[1] for x in A_runs) / NA_tot
        sA_pool = math.sqrt(sum((x[0] * x[2]) ** 2 for x in A_runs)) / NA_tot

        NB_tot = sum(x[0] for x in B_runs)
        hB_tot = sum(x[3] for x in B_runs)
        gB_pool = sum(x[0] * x[1] for x in B_runs) / NB_tot
        sB_pool = math.sqrt(sum((x[0] * x[2]) ** 2 for x in B_runs)) / NB_tot

        # Pure direct-MC Stratum-B 95% CL upper bound (if hB_tot == 0)
        if hB_tot == 0:
            gB_ul95_cons = (ln20 / NB_tot) * w_B_cons
            gB_ul95_a7 = (ln20 / NB_tot) * w_B_a7
            gB_ul95_wp7 = (ln20 / NB_tot) * w_p7_A
        else:
            gB_ul95_cons = None
            gB_ul95_a7 = None
            gB_ul95_wp7 = None

        # Total unbiased estimate (gA + gB)
        g_tot = gA_pool + gB_pool
        s_tot = math.sqrt(sA_pool ** 2 + sB_pool ** 2)
        rat_tot = g_tot / g0
        rat_se = (rat_tot * math.sqrt((s_tot / g_tot) ** 2 + (s0 / g0) ** 2)) if g_tot > 0 else None

        # Standalone stratified Stratum-A ratio (matches original table column)
        rat_A_strat = st_row["Gamma_A"] / g0
        rat_A_strat_se = (
            rat_A_strat * math.sqrt((st_row["sigma_A"] / st_row["Gamma_A"]) ** 2 + (s0 / g0) ** 2)
            if st_row["Gamma_A"] > 0 else None
        )

        # Full-domain 95% CL upper limits
        if hA_tot == 0 and hB_tot == 0:
            # Exact frequentist joint-likelihood 95% CL UL on Gamma_A + Gamma_B:
            # P(k_A=0, k_B=0) = exp(-(N_A p_A + N_B p_B)) <= 0.05 for all Gamma_A + Gamma_B >= ln(20) * max(w_A/N_A, w_B/N_B)
            g_ul95_A_only = (ln20 / NA_tot) * w_p7_A
            g_ul95_joint_cons = ln20 * max(w_p7_A / NA_tot, w_B_cons / NB_tot)
            g_ul95_joint_a7 = ln20 * max(w_p7_A / NA_tot, w_B_a7 / NB_tot)
            g_ul95_joint_wp7 = ln20 * max(w_p7_A / NA_tot, w_p7_A / NB_tot)
            g_ul95_sum_cons = g_ul95_A_only + gB_ul95_cons
            # Propagate small M0 denominator uncertainty conservatively (or report central ratio)
            r_ul95_A_only = g_ul95_A_only / g0
            r_ul95_joint_cons = g_ul95_joint_cons / g0
            r_ul95_joint_a7 = g_ul95_joint_a7 / g0
            r_ul95_joint_wp7 = g_ul95_joint_wp7 / g0
            r_ul95_sum_cons = g_ul95_sum_cons / g0
            r_ul95_tot_cons = r_ul95_joint_cons
        else:
            g_ul95_A_only = None
            g_ul95_joint_cons = None
            g_ul95_joint_a7 = None
            g_ul95_joint_wp7 = None
            g_ul95_sum_cons = None
            r_ul95_A_only = None
            r_ul95_joint_cons = None
            r_ul95_joint_a7 = None
            r_ul95_joint_wp7 = None
            r_ul95_sum_cons = None
            # Conservative 95% CL upper bound on total ratio (A upper 95% CL + B 95% CL)
            # For small integer hit counts (e.g. k=1..17), use exact Poisson 95% UL factor on mean weight * k_ul95 / N_A,
            # or normal 1.645 sigma (and exact Poisson UL for k=1: 4.744)
            # Exact Garwood 95% one-sided Poisson UL: chi2.ppf(0.95, 2*(k+1))/2
            from scipy.stats import chi2
            k_ul95 = 0.5 * float(chi2.ppf(0.95, 2 * (hA_tot + 1)))
            w_mean_hit_A = (gA_pool * NA_tot / hA_tot) if hA_tot > 0 else w_p7_A
            gA_ul95_pois = (k_ul95 / NA_tot) * w_mean_hit_A
            gA_ul95_norm = gA_pool + 1.6448536269514722 * sA_pool
            gA_ul95 = max(gA_ul95_pois, gA_ul95_norm)
            r_ul95_tot_cons = (gA_ul95 + (gB_ul95_cons if gB_ul95_cons is not None else (gB_pool + 1.6448536269514722 * sB_pool))) / g0

        row_s = {
            "env": ename, "m_g": mg, "m_over_mpert": mg / mp, "K_mean": Km,
            "Gamma_M0_2M": g0, "sigma_M0_2M": s0,
            "N_A_strat": st_row["N_A"], "hits_A_strat": st_row["hits_A"],
            "Gamma_A_strat": st_row["Gamma_A"], "sigma_A_strat": st_row["sigma_A"],
            "ratio_A_strat": rat_A_strat, "ratio_A_strat_se": rat_A_strat_se,
            "N_A_pooled": NA_tot, "hits_A_pooled": hA_tot,
            "Gamma_A_pooled": gA_pool, "sigma_A_pooled": sA_pool,
            "N_B_pooled": NB_tot, "hits_B_pooled": hB_tot,
            "Gamma_B_pooled": gB_pool, "sigma_B_pooled": sB_pool,
            "Gamma_B_ul95_wcap": gB_ul95_cons,
            "Gamma_B_ul95_wa7": gB_ul95_a7,
            "Gamma_B_ul95_wp7": gB_ul95_wp7,
            "ratio_B_ul95_wcap_to_M0": (gB_ul95_cons / g0) if gB_ul95_cons is not None else None,
            "ratio_B_ul95_wa7_to_M0": (gB_ul95_a7 / g0) if gB_ul95_a7 is not None else None,
            "ratio_B_ul95_wp7_to_M0": (gB_ul95_wp7 / g0) if gB_ul95_wp7 is not None else None,
            "ratio_B_ul95_wcap_to_GammaA": (gB_ul95_cons / gA_pool) if (gB_ul95_cons is not None and gA_pool > 0) else None,
            "ratio_tot_pooled": rat_tot, "ratio_tot_pooled_se": rat_se,
            "ratio_ul95_A_only_pooled": r_ul95_A_only,
            "ratio_ul95_full_joint_wcap": r_ul95_joint_cons,
            "ratio_ul95_full_joint_wa7": r_ul95_joint_a7,
            "ratio_ul95_full_joint_wp7": r_ul95_joint_wp7,
            "ratio_ul95_full_sum_wcap": r_ul95_sum_cons,
            "ratio_ul95_total_conservative": r_ul95_tot_cons,
            "suppression_factor_lower_bound_95CL": (1.0 / r_ul95_tot_cons) if (r_ul95_tot_cons is not None and r_ul95_tot_cons > 0) else None,
        }
        summary_rows.append(row_s)
        if hA_tot > 0 or hB_tot > 0:
            b_str = (
                f"<{row_s['ratio_B_ul95_wcap_to_M0']:.4f}xM0 ({row_s['ratio_B_ul95_wcap_to_GammaA']:.2f}xG_A)"
                if row_s["ratio_B_ul95_wcap_to_M0"] is not None
                else f"{gB_pool/g0:.4f}±{sB_pool/g0:.4f}xM0"
            )
            print(
                f"  {ename:20s} m={mg:.2e} (m/mp={mg/mp:.2f}) | "
                f"A+B(A:{NA_tot//1000}k h={hA_tot:2d}, B:{NB_tot//1000}k h={hB_tot}): {rat_tot:.4f}±{rat_se:.4f}xM0 | "
                f"B: {b_str} | tot 95% UL<{r_ul95_tot_cons:.4f}xM0 (>{1/r_ul95_tot_cons:.1f}x)",
                flush=True,
            )
        else:
            print(
                f"  {ename:20s} m={mg:.2e} (m/mp={mg/mp:.2f}) | "
                f"A(pool {NA_tot//1000}k, h=0): <{r_ul95_A_only:.4f}xM0 | "
                f"B(pool {NB_tot//1000}k, h=0): <{row_s['ratio_B_ul95_wcap_to_M0']:.4f}xM0 | "
                f"FULL(A+B) joint 95% UL<{r_ul95_joint_cons:.4f}xM0 (>{1/r_ul95_joint_cons:.1f}x) [sum<{r_ul95_sum_cons:.4f}xM0]",
                flush=True,
            )

    # Also include GC_47Tuc 1e22 g (pooling unstratified 60k + new stratified N_A=300k, N_B=100k!)
    r47_1e22 = rh_lookup[("GC_47Tuc_np1e4_s10", 22.0)]
    e47 = res["extra_deep_tail"]["GC_47Tuc_1.00e+22_strat"]
    w47_rec = w_dict["GC_47Tuc_np1e4_s10_1.00e+22"]
    wcap47_1e22 = w47_rec["w_bar_cap"]
    wp7_47 = wcap47_1e22 * r47_1e22["w_p7_over_cap"]
    wBa7_47 = wcap47_1e22 * w47_rec["B_w_a7_over_wcap"]
    g0_47 = r47_1e22["Gamma_M0_2M"]; s0_47 = r47_1e22["sigma_M0_2M"]
    NA47_tot = r47_1e22["n_mc"] + e47["N_A"]
    NB47_tot = r47_1e22["n_mc"] + e47["N_B"]
    hA47_tot = r47_1e22["n_mrg_hits"] + e47["hits_A"]
    hB47_tot = e47["hits_B"]
    gA47_ul = (ln20 / NA47_tot) * wp7_47 if hA47_tot == 0 else None
    gB47_ul = (ln20 / NB47_tot) * wcap47_1e22 if hB47_tot == 0 else None
    g47_joint = ln20 * max(wp7_47 / NA47_tot, wcap47_1e22 / NB47_tot) if (hA47_tot == 0 and hB47_tot == 0) else None
    g47_joint_a7 = ln20 * max(wp7_47 / NA47_tot, wBa7_47 / NB47_tot) if (hA47_tot == 0 and hB47_tot == 0) else None
    g47_joint_wp7 = ln20 * max(wp7_47 / NA47_tot, wp7_47 / NB47_tot) if (hA47_tot == 0 and hB47_tot == 0) else None
    g47_sum = (gA47_ul + gB47_ul) if (gA47_ul is not None and gB47_ul is not None) else None
    row_47 = {
        "env": "GC_47Tuc_np1e4_s10", "m_g": 1e22, "m_over_mpert": r47_1e22["m_over_mpert"],
        "K_mean": r47_1e22["K_mean"],
        "Gamma_M0_2M": g0_47, "sigma_M0_2M": s0_47,
        "N_A_pooled": NA47_tot, "hits_A_pooled": hA47_tot, "Gamma_A_pooled": e47["Gamma_A"] * e47["N_A"] / NA47_tot, "sigma_A_pooled": e47["sigma_A"] * e47["N_A"] / NA47_tot,
        "N_B_pooled": NB47_tot, "hits_B_pooled": hB47_tot, "Gamma_B_pooled": e47["Gamma_B"] * e47["N_B"] / NB47_tot, "sigma_B_pooled": e47["sigma_B"] * e47["N_B"] / NB47_tot,
        "Gamma_B_ul95_wcap": gB47_ul,
        "ratio_B_ul95_wcap_to_M0": (gB47_ul / g0_47) if gB47_ul is not None else None,
        "ratio_ul95_A_only_pooled": (gA47_ul / g0_47) if gA47_ul is not None else None,
        "ratio_ul95_full_joint_wcap": (g47_joint / g0_47) if g47_joint is not None else None,
        "ratio_ul95_full_joint_wa7": (g47_joint_a7 / g0_47) if g47_joint_a7 is not None else None,
        "ratio_ul95_full_joint_wp7": (g47_joint_wp7 / g0_47) if g47_joint_wp7 is not None else None,
        "ratio_ul95_full_sum_wcap": (g47_sum / g0_47) if g47_sum is not None else None,
        "ratio_ul95_total_conservative": (g47_joint / g0_47) if g47_joint is not None else None,
        "suppression_factor_lower_bound_95CL": (g0_47 / g47_joint) if g47_joint is not None else None,
        "ratio_ul95_earlier_unstrat60k_wp7": r47_1e22["ratio_ul95_p7"],
    }
    summary_rows.append(row_47)
    if g47_joint is not None:
        print(
            f"  {'GC_47Tuc_np1e4_s10':20s} m=1.00e+22 (m/mp={r47_1e22['m_over_mpert']:.2f}) | "
            f"A(pool {NA47_tot//1000}k, h=0): <{gA47_ul/g0_47:.4f}xM0 | B(pool {NB47_tot//1000}k, h=0): <{gB47_ul/g0_47:.4f}xM0 | "
            f"FULL(A+B) joint 95% UL<{g47_joint/g0_47:.4f}xM0 (>{g0_47/g47_joint:.1f}x) [sum<{g47_sum/g0_47:.4f}xM0; earlier 60k<{r47_1e22['ratio_ul95_p7']:.2f}xM0]",
            flush=True,
        )

    res["propagated_summary"] = summary_rows
    res["elapsed_total_s"] = time.time() - t0
    save_atomic(out_path, res)
    print(f"\nSTRATUM-B AUDIT COMPLETE in {time.time() - t0:.1f} s", flush=True)


if __name__ == "__main__":
    main()
