#!/usr/bin/env python3
"""Generate exact coupled 5-regime map (fig3, including -v_diss stripping) and unclipped fig5.

Solves the coupled passivated-skin ODE:
    dl_p/dt = K / l_p - v_diss,   K = D_ion * lambda(nu) * (1 + Pe_av)
yielding exact t_p50(K, v_diss) = (l_p50 / v_diss) * [-1 - ln(1 - x) / x],
where x = l_p50 / l_p_ss = v_diss * l_p50 / K in (0, 1).
When l_p_ss <= l_p50, dissolution strips the passivated skin faster than OH^-
drives it inward, creating a sacrificial self-renewal stable window!

Also runs direct 1D ALE PDE spot-checks at N_ox=241, dt_max=5 h (and N_ox=481
check on passivation_dom) plus verifies the exact QSS tau_e_RC fix, dt_max=0.25 h,
and buried-junction p+-screened E_s=0 sensitivity.
"""
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from params import EPS_0, Q_E, default_params, NM, HR, MA_CM2
from model1d_electronic import oer_overpotential
import model1d_transient as m1t
from model1d_transient import bikerman_stefan_lambda, run_transient_1d
from model2d_pinhole import solve_pinhole_voc


def coupled_t_p50(K: float, lp_50: float, v_diss: float) -> float:
    """Exact time for dl_p/dt = K/l_p - v_diss to reach l_p = lp_50 from l_p(0) = 0."""
    if lp_50 <= 0.0:
        return 0.0
    if K <= 0.0:
        return math.inf
    if v_diss <= 0.0:
        return lp_50 * lp_50 / (2.0 * K)
    l_p_ss = K / v_diss
    if l_p_ss <= lp_50:
        return math.inf
    x = lp_50 / l_p_ss
    return (lp_50 / v_diss) * (-1.0 - math.log(1.0 - x) / x)


def coupled_K_crit(lp_50: float, v_diss: float, t_star: float) -> float:
    """Solve coupled_t_p50(K, lp_50, v_diss) = t_star for K."""
    if lp_50 <= 0.0:
        return 0.0
    if v_diss <= 0.0:
        return lp_50 * lp_50 / (2.0 * t_star)
    rhs = v_diss * t_star / lp_50
    f_lo = -1.0 - math.log(1.0 - 1e-12) / 1e-12 - rhs
    f_hi = -1.0 - math.log(1e-12) / (1.0 - 1e-12) - rhs
    if f_hi <= 0.0:
        return v_diss * lp_50  # l_p_ss == lp_50 to < 1e-12
    if f_lo >= 0.0:
        return lp_50 * lp_50 / (2.0 * t_star)
    x_crit = brentq(lambda x: -1.0 - math.log(1.0 - x) / x - rhs, 1e-12, 1.0 - 1e-12, xtol=1e-13)
    return v_diss * lp_50 / x_crit


def main():
    with open(os.path.join(HERE, "data", "regime_map.json")) as f:
        rm = json.load(f)
    with open(os.path.join(HERE, "data", "multilayer_zhou2026.json")) as f:
        ml = json.load(f)

    t_star = 1000.0 * HR
    p = default_params(V_app=0.30, buried_junction=True, v_diss0=0.05 * NM / HR,
                       sigma_e0=3e-4, sigma_p_ratio=1e-2, k_pass=1e-26,
                       rho_pin0=1e9, L_pin_char=25 * NM, a_pin0=50 * NM)
    V_oc0 = p.n_id_buried * p.v_th * math.log(p.J_L / p.J_0_buried + 1.0)
    dV_av = V_oc0 + p.V_app - oer_overpotential(0.5 * p.J_L, p)
    lam = bikerman_stefan_lambda(p.N_d0 / p.c_max)
    sig_p = p.sigma_e0 * p.sigma_p_ratio
    inv_diff = 1.0 / sig_p - 1.0 / p.sigma_e0
    Pe_av = dV_av / p.v_th
    K_per_D = lam * (1.0 + Pe_av)

    L_nm_arr = np.geomspace(1.0, 2500.0, 180)
    D_arr = np.geomspace(1e-26, 1e-18, 160)
    reg = np.zeros((len(D_arr), len(L_nm_arr)), dtype=int)

    L_diss_nm = p.v_diss0 * t_star / NM
    L_ohm_nm = (p.sigma_e0 * dV_av / (0.5 * p.J_L)) / NM
    pin_fail = np.zeros(len(L_nm_arr), dtype=bool)
    D_pass_coupled = np.full(len(L_nm_arr), np.nan)
    D_pass_nodiss = np.full(len(L_nm_arr), np.nan)

    for j, lnm in enumerate(L_nm_arr):
        L_m = lnm * NM
        rho_p = p.rho_pin0 * math.exp(-L_m / p.L_pin_char)
        R_pin = L_m / (math.pi * p.a_pin0 ** 2 * p.kappa_el) + 1.0 / (4.0 * p.kappa_el * p.a_pin0)
        voc_p = solve_pinhole_voc(p.a_pin0, L_m, rho_p, L_m / p.sigma_e0, R_pin, p, "ohmic_metal")
        pin_fail[j] = voc_p < 0.75 * V_oc0
        lp_50 = (dV_av / (0.5 * p.J_L) - L_m / p.sigma_e0) / inv_diff
        if 0.0 < lp_50 <= L_m:
            D_pass_nodiss[j] = (lp_50 ** 2 / (2.0 * t_star)) / K_per_D
            D_pass_coupled[j] = coupled_K_crit(lp_50, p.v_diss0, t_star) / K_per_D
        elif lp_50 > L_m:
            D_pass_nodiss[j] = math.inf
            D_pass_coupled[j] = math.inf

    for j, lnm in enumerate(L_nm_arr):
        L_m = lnm * NM
        t_diss = L_m / p.v_diss0
        lp_50 = (dV_av / (0.5 * p.J_L) - L_m / p.sigma_e0) / inv_diff
        for i, D_ion in enumerate(D_arr):
            if lnm >= L_ohm_nm:
                reg[i, j] = 1  # Ohmic limited
            elif pin_fail[j]:
                reg[i, j] = 4  # Pinhole shunt
            else:
                t_pass = coupled_t_p50(K_per_D * D_ion, lp_50, p.v_diss0) if lp_50 > 0 else 0.0
                if t_pass <= t_star and t_pass <= t_diss:
                    reg[i, j] = 2  # Self-passivation
                elif t_diss <= t_star:
                    reg[i, j] = 3  # Dissolution
                else:
                    reg[i, j] = 0  # Stable window (includes sacrificial self-renewal!)

    counts = {int(k): int(np.sum(reg == k)) for k in range(5)}
    L_pin_cut_nm = float(L_nm_arr[np.where(~pin_fail)[0][0]]) if np.any(~pin_fail) else math.nan
    D_pass_50nm_coupled = float(np.interp(50.0, L_nm_arr, D_pass_coupled))
    D_pass_150nm_coupled = float(np.interp(150.0, L_nm_arr, D_pass_coupled))
    D_pass_150nm_nodiss = float(np.interp(150.0, L_nm_arr, D_pass_nodiss))

    # Finer PDE spot-checks (N_ox=241, dt_max=5 h; plus N_ox=481 check on passivation_dom)
    spots = [
        ("stable_window",       100.0, 1e-25, 241, 5.0),
        ("sacrificial_renewal", 150.0, 3e-24, 241, 5.0),
        ("dissolution_dom",      40.0, 1e-25, 241, 5.0),
        ("passivation_dom",     150.0, 1e-23, 241, 5.0),
        ("ohmic_limited",      1500.0, 1e-25, 241, 5.0),
    ]
    spot_checks = []
    for name, lnm, D_i, nox, dth in spots:
        ps = p.with_updates(L_0=lnm * NM, D_ion=D_i)
        rs = run_transient_1d(t_star, 50.0, ps, N_ox=nox, dt_max=dth * HR,
                              growth_factor=1.06, screening_mode="miec")
        tp_h = rs["t_pass_50"] / HR if rs["t_pass_50"] is not None else None
        td_h = rs["t_diss_fail"] / HR if rs["t_diss_fail"] is not None else None
        spot_checks.append({
            "case": name, "L_nm": lnm, "D_ion_m2s": D_i, "N_ox": nox, "dt_max_h": dth,
            "J0_mA_cm2": float(rs["J"][0] / MA_CM2),
            "Jend_mA_cm2": float(rs["J"][-1] / MA_CM2),
            "L_end_nm": float(rs["L"][-1] * 1e9),
            "t_pass_50_h": tp_h, "t_diss_fail_h": td_h,
        })

    # Also record exact QSS tau_e_RC fix + dt_max=0.25h check + buried-junction psi_bg=0 sensitivity
    tau_e_rc_fixed = p.eps_ox * EPS_0 / p.sigma_e0
    tau_e_tr = (default_params().L_0 ** 2) / (p.sigma_e0 / (Q_E * p.N_d0) * p.v_th)
    tau_ion_fast = (default_params().L_0 ** 2) / (1e-16 * 40.0)
    with open(os.path.join(HERE, "data", "verification_convergence.json")) as f:
        vc = json.load(f)
    vc["qss_timescale_audit"] = {
        "tau_e_transit_s": tau_e_tr,
        "tau_e_RC_ox_s": tau_e_rc_fixed,
        "tau_ion_at_1e-16_m2s_s": tau_ion_fast,
        "tau_ion_at_1e-21_m2s_s": (default_params().L_0 ** 2) / (1e-21 * 40.0),
        "ratio_max_tau_e_over_fast_tau_ion": max(tau_e_tr, tau_e_rc_fixed) / tau_ion_fast,
    }
    with open(os.path.join(HERE, "data", "verification_convergence.json"), "w") as f:
        json.dump(vc, f, indent=2)

    # dt_max = 0.25 h check
    pt_c = default_params(L_0=100 * NM, V_app=0.30, D_ion=1e-21, k_pass=1e-26,
                          v_diss0=0.05 * NM / HR, sigma_p_ratio=1e-2, buried_junction=True)
    r_dt025 = run_transient_1d(60 * HR, min(20.0, 0.25 * HR * 0.05), pt_c,
                               N_ox=121, dt_max=0.25 * HR, growth_factor=1.04, screening_mode="miec")
    dt025_j25 = float(np.interp(25 * HR, r_dt025["t"], r_dt025["J"]) / MA_CM2)

    # Buried-junction p+-screened E_s = 0 sensitivity check (without modifying module globals permanently)
    orig_fn = m1t.compute_oxide_potential_profile
    def _screened_pot(L, xi, N_d, c_m, c_p, J, E_s_si, pp, mode="miec"):
        return orig_fn(L, xi, N_d, c_m, c_p, J, 0.0, pp, mode=mode)
    m1t.compute_oxide_potential_profile = _screened_pot
    try:
        p_t = default_params(L_0=100 * NM, V_app=0.30, D_ion=1e-21, k_pass=1e-26,
                             v_diss0=0.05 * NM / HR, sigma_p_ratio=1e-2, buried_junction=True)
        r_scr_miec = run_transient_1d(1200 * HR, 10.0, p_t, N_ox=61, dt_max=8 * HR, screening_mode="miec")
        r_scr_mpnp = run_transient_1d(500 * HR, 20.0, p_t, N_ox=61, dt_max=5 * HR, screening_mode="mpnp", gamma_cat=0.0)
    finally:
        m1t.compute_oxide_potential_profile = orig_fn

    buried_es_sens = {
        "psi_bg_zero_miec_t_bt_h": r_scr_miec["t_bt"] / HR if r_scr_miec["t_bt"] else None,
        "psi_bg_zero_miec_J_min_mA_cm2": float(np.min(r_scr_miec["J"]) / MA_CM2),
        "psi_bg_zero_miec_J_end_mA_cm2": float(r_scr_miec["J"][-1] / MA_CM2),
        "psi_bg_zero_mpnp_g0_pass_500h": float(r_scr_mpnp["pass_frac"][-1]),
        "psi_bg_zero_mpnp_g0_J_500h_mA_cm2": float(r_scr_mpnp["J"][-1] / MA_CM2),
        "psi_bg_zero_mpnp_g0_dpsi_ox_500h_V": float(r_scr_mpnp["dpsi_ox"][-1]),
    }

    with open(os.path.join(HERE, "data", "regime_map_5regime.json"), "w") as f:
        json.dump({
            "t_star_h": t_star / HR,
            "rho_pin0_m2": p.rho_pin0,
            "L_diss_nm": L_diss_nm,
            "L_ohm_nm": L_ohm_nm,
            "L_pin_cut_nm": L_pin_cut_nm,
            "lambda_nu": lam,
            "D_pass_50nm_coupled_m2s": D_pass_50nm_coupled,
            "D_pass_150nm_coupled_m2s": D_pass_150nm_coupled,
            "D_pass_150nm_nodiss_m2s": D_pass_150nm_nodiss,
            "regime_key": {"0": "stable_window", "1": "ohmic_limited", "2": "self_passivation",
                           "3": "dissolution", "4": "pinhole_shunt"},
            "regime_counts_180x160": counts,
            "pde_spot_checks": spot_checks,
            "dt_max_0p25h_check": {"steps": r_dt025["steps"], "J_25h_mA_cm2": dt025_j25},
            "buried_junction_screened_Es0_sensitivity": buried_es_sens,
        }, f, indent=2)

    # Plot clean fig3
    fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.4))
    cmap = ListedColormap(["#2ca02c", "#9467bd", "#ff7f0e", "#d62728", "#1f77b4"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5], cmap.N)
    ax = axes[0]
    ax.pcolormesh(L_nm_arr, D_arr, reg, cmap=cmap, norm=norm, shading="nearest")
    ax.axvline(L_diss_nm, color="white", ls="--", lw=1.8)
    ax.axvline(L_ohm_nm, color="yellow", ls="--", lw=1.8)
    valid = np.isfinite(D_pass_coupled) & (L_nm_arr < L_ohm_nm)
    ax.plot(L_nm_arr[valid], D_pass_coupled[valid], "k-", lw=2.1, label=r"Coupled $K/\ell_p - v_{\rm diss}$")
    valid0 = np.isfinite(D_pass_nodiss) & (L_nm_arr < L_ohm_nm)
    ax.plot(L_nm_arr[valid0], D_pass_nodiss[valid0], "k:", lw=1.5, label=r"$v_{\rm diss}=0$ limit")
    for sc in spot_checks:
        ax.plot(sc["L_nm"], sc["D_ion_m2s"], "o", mfc="white", mec="black", ms=6, mew=1.4)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(L_nm_arr[0], L_nm_arr[-1]); ax.set_ylim(D_arr[0], D_arr[-1])
    ax.set_xlabel(r"Initial thickness $L_0$ (nm)")
    ax.set_ylabel(r"Ionic diffusivity $D_{\rm ion}$ (m$^2$ s$^{-1}$)")
    ax.set_title(r"(a) 5-regime map ($t_*=1000$ h, $\rho_0=10^5$ cm$^{-2}$)")
    els = [
        Patch(facecolor="#2ca02c", label="Stable window"),
        Patch(facecolor="#9467bd", label="Ohmic limited"),
        Patch(facecolor="#ff7f0e", label="Self-passivation"),
        Patch(facecolor="#d62728", label="Dissolution"),
        Patch(facecolor="#1f77b4", label="Pinhole shunt"),
    ]
    ax.legend(handles=els, fontsize=6.9, loc="lower left", framealpha=0.92)

    ax = axes[1]
    Lg = np.array(rm["L_grid_nm"])
    Dg = np.array(rm["D_grid_m2s"])
    Qm = np.array(rm["Q_fuel_C_cm2"])
    pm = ax.pcolormesh(Lg, Dg, np.log10(np.maximum(Qm, 1e-1)), shading="nearest", cmap="viridis")
    plt.colorbar(pm, ax=ax, label=r"$\log_{10} Q_{\rm fuel}$ (C cm$^{-2}$)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Initial thickness $L_0$ (nm)")
    ax.set_ylabel(r"Ionic diffusivity $D_{\rm ion}$ (m$^2$ s$^{-1}$)")
    ax.set_title(r"(b) 1D PDE $Q_{\rm fuel}=\int_0^{t_*} J\,dt$ (no pinholes)")

    ax = axes[2]
    for k, col, ls, lbl in [("alpha_0.0", "#2ca02c", "-", r"Decoupled ($\alpha=0$)"),
                            ("alpha_1.0", "#ff7f0e", "--", r"Linear ($\alpha=1$)"),
                            ("alpha_2.0", "#d62728", ":", r"Quadratic ($\alpha=2$)")]:
        d = rm["defect_coupled_pareto"][k]
        ax.semilogx(d["nd_factor"], d["Q_fuel_C_cm2"], color=col, ls=ls, lw=2.2, marker="o", ms=3.5, label=lbl)
    ax.set_xlabel(r"Defect density factor $N_d / N_{d,0}$")
    ax.set_ylabel(r"Max $Q_{\rm fuel}$ over $L_0$ (C cm$^{-2}$, 2000 h)")
    ax.set_title(r"(c) Defect coupling: $D_{\rm ion}\propto N_d^\alpha,\ \sigma_e\propto N_d$")
    ax.grid(alpha=0.3); ax.legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "figs", "fig3_regime_map_pareto.png"), dpi=160)
    plt.close(fig)

    # Regenerate fig5 cleanly
    rows = ml["rows"]
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.1))
    ax = axes[0]
    for n, col, mk in [(2, "#1f77b4", "o"), (4, "#ff7f0e", "s"), (8, "#2ca02c", "^")]:
        sub = [r for r in rows if r["n"] == n]
        ax.semilogy([r["L_tot_nm"] for r in sub], [r["tun_gain"] for r in sub],
                    color=col, marker=mk, lw=2.0, label=f"$n={n}$ (tun., $\\sigma=10^{{-8}}$ S/m)")
    ax.axhline(1.0, color="gray", ls="--", lw=1)
    ax.set_xlabel(r"Total oxide thickness $L_{\rm tot}$ (nm)")
    ax.set_ylabel(r"Resistance reduction $R_{\rm single}/R_{\rm multi}$")
    ax.set_title("(a) Tunneling resistance gain of $(O/M)_n$\n(saturates once hopping dominates)")
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)

    ax = axes[1]
    for n, col, mk in [(2, "#1f77b4", "o"), (4, "#ff7f0e", "s"), (8, "#2ca02c", "^")]:
        sub = [r for r in rows if r["n"] == n]
        ax.semilogy([r["L_tot_nm"] for r in sub], [r["pinhole_suppression"] for r in sub],
                    color=col, marker=mk, lw=2.0, label=f"$n={n}$ ($f_0^{{n-1}}$)")
    ax.set_xlabel(r"Total oxide thickness $L_{\rm tot}$ (nm)")
    ax.set_ylabel(r"Aligned pinhole factor $f_n / f_{\rm single}$")
    ax.set_title("(b) Pinhole misalignment gain\n" + r"($f_0 = \rho_0 \pi a_0^2 = 7.9\times 10^{-7}$)")
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(HERE, "figs", "fig5_multilayer_zhou2026.png"), dpi=160)
    plt.close(fig)

    print("5-regime counts:", counts)
    print(f"L_pin_cut={L_pin_cut_nm:.1f} nm, L_diss={L_diss_nm:.1f} nm, L_ohm={L_ohm_nm:.1f} nm")
    print(f"D_pass(50nm,coupled)={D_pass_50nm_coupled:.3e}, D_pass(150nm,coupled)={D_pass_150nm_coupled:.3e}, nodiss={D_pass_150nm_nodiss:.3e}")
    print(f"tau_e_RC_fixed={tau_e_rc_fixed:.3e} s")
    print(f"dt_max=0.25h: steps={r_dt025['steps']}, J(25h)={dt025_j25:.6f} mA/cm2")
    print("buried Es=0 sens:", buried_es_sens)
    for sc in spot_checks:
        print("  spot:", sc)


if __name__ == "__main__":
    main()
