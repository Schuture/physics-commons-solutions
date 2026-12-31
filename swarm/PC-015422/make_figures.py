"""Generate 5 publication-quality diagnostic figures + exact analytic L_floor table for PC-015422."""
from __future__ import annotations

import json
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import ionization_nimhd as ion
import weber_davis as wd
import disk_wind_evolution as dwe


def compute_L_floor_table() -> list[dict]:
    """Exact analytic B->inf self-quenching floor L_floor = J_E_quench + J_D(T_D=4000K)."""
    rows = []
    # For fixed h=0.5, mu=28, r_D_end ~ (h^2 * GM mu / (3 kB * 4000)) -> check exact value per scenario
    for sc_name in ["cuk_stewart", "half_earths", "synestia"]:
        st0 = dwe.scenario_initial_state(sc_name)
        sc = st0["sc"]
        R_BL = st0["R_BL"]
        I_E = st0["I_E"]
        vK_BL = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
        Om_K = st0["Om_K_BL"]
        # Exact disk AM at T_D = 4000 K for l_in = sqrt(G M R_BL):
        # d(M_D * sqrt(r_D)) = sqrt(R_BL) * dM_D => M_D * (sqrt(r_D) - sqrt(R_BL)) = const!
        rD_dec = 0.5**2 * dwe.G_N * dwe.M_E * (28.0 * ion.M_P) / (3.0 * ion.K_B * 4000.0)
        rD0 = sc["r_D0_RE"] * dwe.R_E
        MD_dec = sc["M_D0_ML"] * dwe.M_L * (np.sqrt(rD0) - np.sqrt(R_BL)) / (np.sqrt(rD_dec) - np.sqrt(R_BL))
        if MD_dec >= dwe.M_L:
            MD_end, rD_end = MD_dec, rD_dec
        else:
            MD_end = dwe.M_L
            rD_end = (np.sqrt(R_BL) + sc["M_D0_ML"] * (np.sqrt(rD0) - np.sqrt(R_BL))) ** 2
        JD_dec_LEM = MD_end * np.sqrt(dwe.G_N * dwe.M_E * rD_end) / dwe.L_EM
        for gamma, T_BL, mu_mp, label in [
            (1.20, 6000.0, 28.0, "M-ANEOS vapor (gam=1.20, 6kK)"),
            (1.20, 10000.0, 28.0, "M-ANEOS vapor (gam=1.20, 10kK)"),
            (1.15, 6000.0, 28.0, "Nominal (gam=1.15, 6kK)"),
            (1.15, 10000.0, 28.0, "Nominal hot (gam=1.15, 10kK)"),
            (1.15, 15000.0, 28.0, "Very hot (gam=1.15, 15kK)"),
            (1.15, 20000.0, 28.0, "Extreme (gam=1.15, 20kK)"),
            (1.116, 6000.0, 28.0, "M-ANEOS adiabat (gam=1.116, 6kK)"),
            (1.116, 10000.0, 28.0, "M-ANEOS adiabat (gam=1.116, 10kK)"),
            (1.05, 10000.0, 28.0, "Near-isothermal (gam=1.05, 10kK)"),
            (1.16, 6000.0, 12.0, "H-rich volatile (gam=1.16, mu=12, 6kK)"),
        ]:
            h0 = (gamma * ion.K_B * T_BL / (mu_mp * ion.M_P * vK_BL**2)) / (gamma - 1.0)
            if h0 >= 1.0:
                fq = 0.0
            elif h0 <= 0.0:
                fq = 1.0
            else:
                fq = float(brentq(lambda f: wd.bead_on_wire_barrier(f) - h0, 1e-9, 0.999999))
            JE_q = fq * Om_K * I_E / dwe.L_EM
            # Note: for mu=12, disk decoupling radius T_D=4000K differs; keep silicate disk JD_dec_LEM as baseline
            L_floor = JE_q + JD_dec_LEM
            P_q = (2.0 * np.pi / (fq * Om_K) / dwe.SEC_HR) if fq > 0 else np.inf
            # Exact T_BL threshold for L_floor = 1.0 L_EM at this (scenario, R_BL, gamma, mu_mp)
            def _lf_T(T_val: float) -> float:
                h_v = (gamma * ion.K_B * T_val / (mu_mp * ion.M_P * vK_BL**2)) / (gamma - 1.0)
                fq_v = 0.0 if h_v >= 1.0 else float(brentq(lambda f: wd.bead_on_wire_barrier(f) - h_v, 1e-9, 0.999999))
                return fq_v * Om_K * I_E / dwe.L_EM + JD_dec_LEM
            T_crit_1LEM = float(brentq(lambda T_v: _lf_T(T_v) - 1.0, 50.0, 60000.0)) if JD_dec_LEM < 1.0 else np.inf
            rows.append({
                "scenario": sc_name, "R_BL_RE": sc["R_BL_RE"],
                "I_E_over_I_pres": round(st0["I_E_over_I_pres"], 3),
                "P_E0_hr": round(st0["P_E0_hr"], 2),
                "case": label, "gamma": gamma, "T_BL_K": T_BL, "mu_mp": mu_mp,
                "h0": round(h0, 3), "f_quench": round(fq, 4),
                "P_quench_hr": round(P_q, 2) if np.isfinite(P_q) else np.inf,
                "J_E_quench_LEM": round(JE_q, 3), "J_D_dec_LEM": round(JD_dec_LEM, 3),
                "L_floor_LEM": round(L_floor, 3),
                "T_crit_1LEM_K": round(T_crit_1LEM, 0) if np.isfinite(T_crit_1LEM) else np.inf,
                "can_reach_LEM": bool(L_floor <= 1.0),
            })
    return rows


def make_fig1() -> None:
    """Fig 1: Exact thermodynamic launching gate + non-ideal MHD (H/O, A/O) streamline profile."""
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=160)

    # Panel A: critical T_BL vs f_rot = Omega / Omega_K(R_BL)
    ax = axes[0]
    f_arr = np.linspace(0.05, 0.98, 200)
    dphi = np.array([wd.bead_on_wire_barrier(f) for f in f_arr])
    vK2 = dwe.V_K_RE**2
    for gam, mu, ls, col, lbl in [
        (1.20, 28.0, "-", "#b2182b", r"$\gamma=1.20$ (M-ANEOS vapor, $\mu=28$)"),
        (1.15, 28.0, "-", "#2166ac", r"$\gamma=1.15$ (nominal, $\mu=28$)"),
        (1.116, 28.0, "--", "#4daf4a", r"$\gamma=1.116$ (M-ANEOS adiabat, $\mu=28$)"),
        (1.05, 28.0, ":", "#762a83", r"$\gamma=1.05$ (near-isothermal, $\mu=28$)"),
        (1.16, 12.0, "-.", "#ff7f00", r"$\gamma=1.16$, $\mu=12$ (H-rich volatile)"),
    ]:
        T_crit = ((gam - 1.0) / gam) * dphi * mu * ion.M_P * vK2 / ion.K_B
        ax.plot(f_arr, T_crit / 1e3, ls=ls, color=col, lw=2.0, label=lbl)

    # Mark actual scenario initial f_rot values (derived self-consistently from scenario_initial_state)
    f_can_nom = dwe.scenario_initial_state("canonical")["f_rot0"]
    f_cs_nom = dwe.scenario_initial_state("cuk_stewart")["f_rot0"]
    f_cs_p1 = dwe.scenario_initial_state("cuk_stewart", I_E_over_I_pres=1.0)["f_rot0"]
    for fx, txt, xoff in [
        (f_can_nom, "Can. nom.\n(8.3h)", 0.015),
        (f_cs_nom, "CS nom.\n(3.3h)", 0.0),
        (f_cs_p1, "CS $1.0\\,I_{\\rm pres}$\n(2.3h)", 0.0),
    ]:
        ax.axvline(fx, color="0.6", ls="--", lw=0.9, zorder=0)
        ax.text(fx + xoff, 22.1, txt, fontsize=7.6, color="0.25", ha="center", va="top",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.88))

    ax.set_ylim(0, 23)
    ax.set_xlim(0.05, 0.98)
    ax.set_xlabel(r"Dimensionless spin $f_{\rm rot} = \Omega_\oplus / \Omega_K(R_{\rm BL})$")
    ax.set_ylabel(r"Minimum $T_{\rm BL,crit}$ at $R_{\rm BL}=1\,R_\oplus$ (kK; $\propto R_{\rm BL}^{-1}$)")
    ax.set_title(r"(a) Rigid-field launching barrier ($R_{\rm BL}=1.0\,R_\oplus$)")
    ax.legend(fontsize=7.3, loc="upper right", bbox_to_anchor=(0.99, 0.80), frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: Non-ideal MHD streamline profile for representative fast-spin case
    # P=2.5 hr, R_BL=1.30 R_E, T0=6000 K, rho0=1e-6 g/cm^3, B0=8000 G
    ax = axes[1]
    sol = wd.solve_weber_davis(
        1.15, 2.0,
        (2.0 * np.pi / (2.5 * 3600.0)) * (1.3 * dwe.R_E) / np.sqrt(dwe.G_N * dwe.M_E / (1.3 * dwe.R_E)),
        1.15 * ion.K_B * 6000.0 / (28.0 * ion.M_P * (dwe.G_N * dwe.M_E / (1.3 * dwe.R_E))),
        (8000.0**2 / (4.0 * np.pi * 1e-6)) / (dwe.G_N * dwe.M_E / (1.3 * dwe.R_E)),
    )
    r_grid = np.geomspace(1.0, 12.0, 140)
    tr = wd.trace_streamline(sol, r_grid)
    R0 = 1.3 * dwe.R_E
    vK0 = np.sqrt(dwe.G_N * dwe.M_E / R0)
    ReM_O, ReM_A, ReM_H, HO, AO = [], [], [], [], []
    for k in range(len(r_grid)):
        rk = r_grid[k] * R0
        rho_k = tr["rho_rho0"][k] * 1e-6
        T_k = tr["T_T0"][k] * 6000.0
        Br_k = tr["Br_B0"][k] * 8000.0
        Bp_k = tr["Bphi_B0"][k] * 8000.0
        Bmag = np.sqrt(Br_k**2 + Bp_k**2)
        vA_r = abs(Br_k) / np.sqrt(4.0 * np.pi * rho_k)
        v_ch = max(vA_r, tr["u_vK0"][k] * vK0)
        st = ion.compute_plasma_state(rho_k, T_k, B_G=Bmag, mode="molecular", sigma_sio_mode="born")
        ReM_O.append(v_ch * rk / st["eta_O"])
        ReM_H.append(v_ch * rk / st["eta_H"])
        ReM_A.append(v_ch * rk / st["eta_A"])
        HO.append(st["H_over_O"])
        AO.append(st["A_over_O"])

    ax.loglog(r_grid, ReM_O, color="#2166ac", lw=2.0, label=r"Ohmic $\mathrm{Re}_{M,O} = v_{\rm ch} r / \eta_O$")
    ax.loglog(r_grid, ReM_H, color="#ff7f00", lw=1.8, ls="--", label=r"Hall $\mathrm{Re}_{M,H} = v_{\rm ch} r / \eta_H$")
    ax.loglog(r_grid, ReM_A, color="#b2182b", lw=2.0, label=r"Ambipolar $\mathrm{Am}_w = v_{\rm ch} r / \eta_A$")
    ax.axhline(10.0, color="0.4", ls=":", lw=1.2, label="Coupling threshold (= 10)")
    ax.axvline(sol["rA_r0"], color="k", ls="-.", lw=1.3, label=rf"Alfvén radius $r_A = {sol['rA_r0']:.2f}\,R_{{\rm BL}}$")
    ax.set_xlabel(r"Radius $r / R_{\rm BL}$")
    ax.set_ylabel("Dimensionless magnetic coupling number")
    ax.set_title(r"(b) Streamline MHD ($P_\oplus=2.5$h, $1.3R_\oplus$, $6$kK, $8$kG)")
    ax.set_ylim(1e-1, 1e11)
    ax.set_xlim(1.0, 12.0)
    ax.legend(fontsize=7.3, loc="lower left", frameon=True)
    ax.grid(True, which="both", alpha=0.2)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig1_launching_and_decoupling.png"))
    plt.close(fig)


def make_fig2() -> None:
    """Fig 2: Angular-momentum removal dL/L_tot vs B_p0 showing self-quenching wall."""
    eg = pd.read_csv(os.path.join(HERE, "evolution_grid.csv"))
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5), dpi=160)

    # Panel A: Cuk-Stewart across geometries (alpha=0.05)
    ax = axes[0]
    sub = eg[eg["scenario"] == "cuk_stewart"]
    for geom, col, lbl in [
        ("monopole_s2", "#b2182b", r"Split-monopole ($s=2$)"),
        ("dipole", "#2166ac", r"Dipole (Matt & Pudritz 2008)"),
        ("superradial_s3", "#4daf4a", r"Super-radial ($s=3$)"),
    ]:
        g1 = sub[(sub["geometry"] == geom) & (sub["model"] == "eos_freeze1600")].sort_values("B_p0_G")
        g2 = sub[(sub["geometry"] == geom) & (sub["model"] == "fixed10kK_nocut")].sort_values("B_p0_G")
        ax.semilogx(g1["B_p0_G"] / 1e3, g1["L_end_LEM"], "-o", color=col, lw=2.0, ms=4.5, label=lbl + " (EOS)")
        ax.semilogx(g2["B_p0_G"] / 1e3, g2["L_end_LEM"], "--", color=col, lw=1.2, alpha=0.7)

    ax.axhline(1.0, color="k", lw=1.2, ls="-", label=r"Present $L_{\rm EM}$ target")
    ax.axhline(1.172, color="#555555", lw=1.2, ls=":", label=r"10 kK floor $1.172\,L_{\rm EM}$ ($1.15\,R_\oplus, 1.44\,I_{\rm pres}$)")
    ax.axvline(8.0, color="#ff7f00", lw=1.3, ls="-.", label=r"Mullen & Gammie (2020) $B_\phi=8$ kG")
    ax.plot([], [], "k--", lw=1.2, alpha=0.7, label="Dashed: fixed 10 kK, no cutoff")
    ax.set_xlabel(r"Open poloidal field $B_{p,0}$ (kG)")
    ax.set_ylabel(r"Final system angular momentum $L_{\rm end} / L_{\rm EM}$")
    ax.set_title(r"(a) Ćuk–Stewart ($1.15\,R_\oplus$, $1.44\,I_{\rm pres}$, $\alpha=0.05$, $\gamma=1.15$)")
    ax.set_ylim(0.9, 2.3)
    ax.legend(fontsize=6.6, loc="lower left", bbox_to_anchor=(0.01, 0.21), frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # Panel B: Compare all 4 impact scenarios (monopole_s2, eos_freeze1600)
    ax = axes[1]
    for sc, col, lbl in [
        ("synestia", "#b2182b", r"Synestia ($2.7\,L_{\rm EM}$, $1.50\,R_\oplus$, $2.72\,I_{\rm pres}$)"),
        ("half_earths", "#ff7f00", r"Half-Earths ($2.3\,L_{\rm EM}$, $1.30\,R_\oplus$, $1.94\,I_{\rm pres}$)"),
        ("cuk_stewart", "#2166ac", r"Ćuk–Stewart ($2.2\,L_{\rm EM}$, $1.15\,R_\oplus$, $1.44\,I_{\rm pres}$)"),
        ("canonical", "#4daf4a", r"Canonical ($1.0\,L_{\rm EM}$, $1.15\,R_\oplus$, $1.36\,I_{\rm pres}$)"),
    ]:
        g = eg[(eg["scenario"] == sc) & (eg["geometry"] == "monopole_s2") & (eg["model"] == "eos_freeze1600")].sort_values("B_p0_G")
        ax.semilogx(g["B_p0_G"] / 1e3, g["L_end_LEM"], "-o", color=col, lw=2.0, ms=4.5, label=lbl)
    ax.axhline(1.0, color="k", lw=1.2, ls="-", label=r"Present $L_{\rm EM}$")
    ax.axvline(8.0, color="#555555", lw=1.2, ls="-.", label=r"$B_\phi=8$ kG")
    ax.set_xlabel(r"Open poloidal field $B_{p,0}$ (kG)")
    ax.set_ylabel(r"Final system angular momentum $L_{\rm end} / L_{\rm EM}$")
    ax.set_title(r"(b) All impact classes ($s=2$, $\alpha=0.05$, enthalpy cap)")
    ax.set_ylim(0.85, 2.85)
    ax.legend(fontsize=7.0, loc="lower left", bbox_to_anchor=(0.01, 0.14), frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_deltaL_and_selfquench.png"))
    plt.close(fig)


def make_fig3() -> None:
    """Fig 3: B_{p,crit}(alpha) for near-isothermal escape hatch (gamma=1.05, T_BL=10 kK)."""
    bc = pd.read_csv(os.path.join(HERE, "b_crit_table.csv"))
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=160)

    ax = axes[0]
    sub = bc[bc["scenario"] == "cuk_stewart"]
    for geom, col, mkr, lbl in [
        ("monopole_s2", "#b2182b", "o", r"Monopole ($s=2$)"),
        ("dipole", "#2166ac", "s", r"Dipole (MP08)"),
        ("superradial_s3", "#4daf4a", "^", r"Super-radial ($s=3$)"),
        ("quadrupole", "#762a83", "D", r"Quadrupole (MP08)"),
    ]:
        g = sub[(sub["geometry"] == geom) & np.isfinite(sub["B_crit_10kK_g105_kG"])].sort_values("alpha")
        ax.loglog(g["alpha"], g["B_crit_10kK_g105_kG"], f"-{mkr}", color=col, lw=2.0, ms=5, label=lbl)

    # Reference alpha^(1/2) slope line matched to monopole CS enthalpy-budget curve
    g_m = sub[(sub["geometry"] == "monopole_s2") & np.isfinite(sub["B_crit_10kK_g105_kG"])].sort_values("alpha")
    pref = float(g_m["B_crit_10kK_g105_kG"].iloc[-1] / np.sqrt(g_m["alpha"].iloc[-1]))
    a_ref = np.array([1e-4, 1e-1])
    ax.loglog(a_ref, pref * np.sqrt(a_ref), "k--", lw=1.0, alpha=0.6, label=r"$\propto \alpha^{1/2}$ scaling")
    ax.axhline(8.0, color="#ff7f00", ls="-.", lw=1.4, label=r"Mullen & Gammie (2020) $B_\phi=8$ kG")
    ax.set_xlabel(r"Disk turbulent viscosity $\alpha$")
    ax.set_ylabel(r"Critical open poloidal field $B_{p,\rm crit}$ (kG)")
    ax.set_title(r"(a) $B_{p,\rm crit}$ ($\gamma=1.05$, $10$kK, $1.15\,R_\oplus$, $1.44\,I_{\rm pres}$)")
    ax.set_ylim(2, 2.5e4)
    ax.legend(fontsize=7.1, loc="lower right", frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    # Panel B: Analytic L_floor(T_BL, gamma) across 3 high-L scenarios
    ax = axes[1]
    T_arr = np.linspace(4000, 22000, 120)
    sc = dwe.IMPACT_SCENARIOS["cuk_stewart"]
    R_BL = sc["R_BL_RE"] * dwe.R_E
    I_E = sc["I_frac"] * dwe.M_E * R_BL**2
    vK_BL = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
    Om_K = np.sqrt(dwe.G_N * dwe.M_E / R_BL**3)
    rD_dec = 0.5**2 * dwe.G_N * dwe.M_E * (28.0 * ion.M_P) / (3.0 * ion.K_B * 4000.0)
    rD0 = sc["r_D0_RE"] * dwe.R_E
    MD_dec = sc["M_D0_ML"] * dwe.M_L * (np.sqrt(rD0) - np.sqrt(R_BL)) / (np.sqrt(rD_dec) - np.sqrt(R_BL))
    JD_dec = MD_dec * np.sqrt(dwe.G_N * dwe.M_E * rD_dec) / dwe.L_EM
    for gam, col, ls, lbl in [
        (1.20, "#b2182b", "-", r"$\gamma=1.20$ (M-ANEOS vapor)"),
        (1.15, "#2166ac", "-", r"$\gamma=1.15$ (nominal)"),
        (1.116, "#4daf4a", "--", r"$\gamma=1.116$ (M-ANEOS adiabat)"),
        (1.05, "#762a83", ":", r"$\gamma=1.05$ (near-isothermal)"),
    ]:
        Lf = []
        for T in T_arr:
            h0 = (gam * ion.K_B * T / (28.0 * ion.M_P * vK_BL**2)) / (gam - 1.0)
            fq = 0.0 if h0 >= 1.0 else float(brentq(lambda f: wd.bead_on_wire_barrier(f) - h0, 1e-9, 0.999999))
            Lf.append(fq * Om_K * I_E / dwe.L_EM + JD_dec)
        ax.plot(T_arr / 1e3, Lf, color=col, ls=ls, lw=2.0, label=lbl)
    ax.axhline(1.0, color="k", lw=1.2, ls="-", label=r"Present $L_{\rm EM}$")
    ax.axhline(JD_dec, color="0.5", lw=1.0, ls="--", label=rf"$J_D(t_{{\rm dec}})={JD_dec:.2f}\,L_{{\rm EM}}$")
    ax.set_xlabel(r"Boundary-layer base temperature $T_{\rm BL}$ (kK)")
    ax.set_ylabel(r"Hard self-quench floor $L_{\rm floor} / L_{\rm EM}$ ($B\to\infty$)")
    ax.set_title(r"(b) Floor $L_{\rm floor}(T_{\rm BL}, \gamma)$ (CS, $1.15\,R_\oplus$, $1.44\,I_{\rm pres}$)")
    ax.set_ylim(0.20, 1.80)
    ax.legend(fontsize=7.3, loc="upper right", frameon=True)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_bcrit_phase_diagram.png"))
    plt.close(fig)


def make_fig4() -> None:
    """Fig 4: Explicit boundary-layer radius (R_BL) dependence of L_floor and T_BL,crit."""
    rbl_df = pd.read_csv(os.path.join(HERE, "rbl_dependence.csv"))
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5), dpi=160)

    r_dense = np.linspace(1.00, 1.75, 100)
    rD_dec = 0.5**2 * dwe.G_N * dwe.M_E * (28.0 * ion.M_P) / (3.0 * ion.K_B * 4000.0)

    def _lf_curve(sc_name: str, r_arr: np.ndarray, T_K: float, gam: float, mode: str = "ifrac") -> np.ndarray:
        sc = dwe.IMPACT_SCENARIOS[sc_name]
        out = []
        for rbl in r_arr:
            R_BL = rbl * dwe.R_E
            if mode == "ls_twozone":
                I_E = dwe.ls_twozone_inertia_ratio(rbl) * dwe.I_E_PRESENT
            else:
                I_E = sc["I_frac"] * dwe.M_E * R_BL**2
            vK = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
            OmK = np.sqrt(dwe.G_N * dwe.M_E / R_BL**3)
            rD0 = sc["r_D0_RE"] * dwe.R_E
            MD_dec = sc["M_D0_ML"] * dwe.M_L * (np.sqrt(rD0) - np.sqrt(R_BL)) / (np.sqrt(rD_dec) - np.sqrt(R_BL))
            if MD_dec >= dwe.M_L:
                MD_end, rD_end = MD_dec, rD_dec
            else:
                MD_end = dwe.M_L
                rD_end = (np.sqrt(R_BL) + sc["M_D0_ML"] * (np.sqrt(rD0) - np.sqrt(R_BL))) ** 2
            JD_end = MD_end * np.sqrt(dwe.G_N * dwe.M_E * rD_end) / dwe.L_EM
            h0 = (gam * ion.K_B * T_K / (28.0 * ion.M_P * vK**2)) / (gam - 1.0)
            fq = 0.0 if h0 >= 1.0 else float(brentq(lambda f: wd.bead_on_wire_barrier(f) - h0, 1e-9, 0.999999))
            out.append(fq * OmK * I_E / dwe.L_EM + JD_end)
        return np.array(out)

    styles = [
        ("cuk_stewart", "#2166ac", "o", r"Ćuk–Stewart (nom. $1.15\,R_\oplus$)"),
        ("half_earths", "#ff7f00", "s", r"Half-Earths (nom. $1.30\,R_\oplus$)"),
        ("synestia", "#b2182b", "^", r"Synestia (nom. $1.50\,R_\oplus$)"),
    ]

    # Panel A: L_floor vs R_BL at gamma=1.15, T_BL=10 kK, comparing nominal I_frac*M*R_BL^2 (solid)
    # and Lock & Stewart (2017) two-zone inertia I_LS(R_BL) (dashed), with 1 MG RK4 markers overlaid
    ax = axes[0]
    sub115 = rbl_df[np.isclose(rbl_df["gamma"], 1.15)]
    for sc_name, col, mkr, lbl in styles:
        y_an = _lf_curve(sc_name, r_dense, 10000.0, 1.15, mode="ifrac")
        y_ls = _lf_curve(sc_name, r_dense, 10000.0, 1.15, mode="ls_twozone")
        ax.plot(r_dense, y_an, color=col, lw=2.0, label=lbl)
        ax.plot(r_dense, y_ls, color=col, lw=1.6, ls="--", alpha=0.9)
        g = sub115[sub115["scenario"] == sc_name]
        ax.plot(g["R_BL_RE"], g["L_end_1MG_rk4_LEM"], mkr, color=col, ms=5.8, mfc="white", mew=1.4)
        nom = g[g["is_nominal_RBL"]]
        ax.plot(nom["R_BL_RE"], nom["L_end_1MG_rk4_LEM"], mkr, color=col, ms=8.0, zorder=5)
    ax.axhline(1.0, color="k", lw=1.2, ls="-", label=r"Present $L_{\rm EM}$ target")
    ax.plot([], [], "k--", lw=1.6, label=r"Dashed: Lock & Stewart two-zone $I_{\rm LS}(R_{\rm BL})$")
    ax.plot([], [], "ko", mfc="white", mew=1.4, ms=5.5, label="1 MG RK4 (filled = nominal $R_{\\rm BL}$)")
    ax.set_xlabel(r"Boundary-layer radius $R_{\rm BL} / R_\oplus$")
    ax.set_ylabel(r"Self-quenching floor $L_{\rm floor} / L_{\rm EM}$ ($T_{\rm BL}=10$ kK)")
    ax.set_title(r"(a) Floor vs $R_{\rm BL}$ ($\gamma=1.15$, $10$kK: $I_{\rm frac}MR_{\rm BL}^2$ vs $I_{\rm LS}$)")
    ax.set_xlim(0.97, 1.78)
    ax.set_ylim(0.45, 1.92)
    ax.legend(fontsize=6.5, loc="upper right", frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: T_BL,crit(R_BL) for L_floor = 1.0 L_EM at gamma=1.15 (solid) and gamma=1.20 (dashed)
    ax = axes[1]
    for sc_name, col, mkr, lbl in styles:
        for gam, ls in [(1.15, "-"), (1.20, "--")]:
            g = rbl_df[(rbl_df["scenario"] == sc_name) & np.isclose(rbl_df["gamma"], gam)].sort_values("R_BL_RE")
            lab = (lbl + r" ($\gamma=1.15$)") if gam == 1.15 else None
            ax.plot(g["R_BL_RE"], g["T_BL_crit_1LEM_K"] / 1e3, ls=ls, color=col, lw=1.9, label=lab)
            if gam == 1.15:
                nom = g[g["is_nominal_RBL"]]
                ax.plot(nom["R_BL_RE"], nom["T_BL_crit_1LEM_K"] / 1e3, mkr, color=col, ms=7.5, zorder=5)
    ax.plot([], [], "k--", lw=1.6, label=r"Dashed: $\gamma=1.20$ (M-ANEOS vapor)")
    ax.axhline(10.0, color="0.4", lw=1.2, ls=":", label=r"Reference $T_{\rm BL}=10$ kK")
    ax.set_xlabel(r"Boundary-layer radius $R_{\rm BL} / R_\oplus$")
    ax.set_ylabel(r"Threshold $T_{\rm BL,crit}$ for $L_{\rm floor}=1.0\,L_{\rm EM}$ (kK)")
    ax.set_title(r"(b) Temperature threshold vs $R_{\rm BL}$ ($I_\oplus=I_{\rm frac}M_\oplus R_{\rm BL}^2$)")
    ax.set_xlim(0.97, 1.78)
    ax.set_ylim(7.5, 27.5)
    ax.legend(fontsize=7.0, loc="upper right", frameon=True)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig4_rbl_dependence.png"))
    plt.close(fig)


def make_fig5() -> None:
    """Fig 5: Explicit proto-Earth moment-of-inertia (I_E / I_E_present) dependence of L_floor and B_crit."""
    ind = pd.read_csv(os.path.join(HERE, "inertia_dependence.csv"))
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6), dpi=160)

    rD_dec = 0.5**2 * dwe.G_N * dwe.M_E * (28.0 * ion.M_P) / (3.0 * ion.K_B * 4000.0)
    styles = [
        ("cuk_stewart", "#2166ac", "o", r"Ćuk–Stewart ($1.15\,R_\oplus$)"),
        ("half_earths", "#ff7f00", "s", r"Half-Earths ($1.30\,R_\oplus$)"),
        ("synestia", "#b2182b", "^", r"Synestia ($1.50\,R_\oplus$)"),
    ]

    # Panel A: L_floor vs I_E / I_pres at gamma=1.15 (solid) and gamma=1.20 (dashed), T_BL=10 kK
    ax = axes[0]
    ax.axvspan(1.18, 1.62, color="#e0ecf4", alpha=0.75, zorder=0,
               label=r"Lock & Stewart (2017) heated/oblate ($\sim 1.2\text{--}1.6\,I_{\rm pres}$)")
    for sc_name, col, mkr, lbl in styles:
        sc = dwe.IMPACT_SCENARIOS[sc_name]
        st_nom = dwe.scenario_initial_state(sc_name)
        R_BL = st_nom["R_BL"]
        vK = np.sqrt(dwe.G_N * dwe.M_E / R_BL)
        OmK = st_nom["Om_K_BL"]
        rD0 = st_nom["r_D0"]
        MD_dec = sc["M_D0_ML"] * dwe.M_L * (np.sqrt(rD0) - np.sqrt(R_BL)) / (np.sqrt(rD_dec) - np.sqrt(R_BL))
        JD_end = MD_dec * np.sqrt(dwe.G_N * dwe.M_E * rD_dec) / dwe.L_EM
        I_arr = np.linspace(1.0, max(st_nom["I_E_over_I_pres"], 1.6), 60)
        for gam, ls in [(1.15, "-"), (1.20, "--")]:
            h0 = (gam * ion.K_B * 10000.0 / (28.0 * ion.M_P * vK**2)) / (gam - 1.0)
            fq = float(brentq(lambda f: wd.bead_on_wire_barrier(f) - h0, 1e-9, 0.999999))
            Lf_arr = (fq * OmK * I_arr * dwe.I_E_PRESENT) / dwe.L_EM + JD_end
            ax.plot(I_arr, Lf_arr, ls=ls, color=col, lw=1.9, label=(lbl + r" ($\gamma=1.15$)") if gam == 1.15 else None)
        g = ind[ind["scenario"] == sc_name].sort_values("I_E_over_I_pres")
        ax.plot(g["I_E_over_I_pres"], g["L_end_1MG_rk4_g115_LEM"], mkr, color=col, ms=5.5, mfc="white", mew=1.4, zorder=4)
        nom = g[g["is_nominal_I"]]
        ax.plot(nom["I_E_over_I_pres"], nom["L_end_1MG_rk4_g115_LEM"], mkr, color=col, ms=8.0, zorder=5)

    ax.axhline(1.0, color="k", lw=1.2, ls="-", label=r"Present $L_{\rm EM}$ target")
    ax.plot([], [], "k--", lw=1.5, label=r"Dashed: $\gamma=1.20$ (M-ANEOS vapor)")
    ax.plot([], [], "ko", mfc="white", mew=1.4, ms=5.5, label="1 MG RK4 (filled = nominal $I_{\\rm frac} M R_{\\rm BL}^2$)")
    ax.set_xlabel(r"Proto-Earth moment of inertia $I_\oplus / I_{\oplus,\rm present}$")
    ax.set_ylabel(r"Self-quenching floor $L_{\rm floor} / L_{\rm EM}$ ($T_{\rm BL}=10$ kK)")
    ax.set_title(r"(a) Floor vs $I_\oplus$ at nominal $R_{\rm BL}$ ($T_{\rm BL}=10$ kK, $\mu=28$)")
    ax.set_xlim(0.94, 2.82)
    ax.set_ylim(0.66, 1.86)
    ax.legend(fontsize=6.3, loc="lower right", frameon=True)
    ax.grid(alpha=0.25)

    # Panel B: B_{p,crit} vs I_E / I_pres at alpha=0.05, 10 kK (enthalpy cap) for gamma=1.05 and finite gamma=1.15
    ax = axes[1]
    ax.axvspan(1.18, 1.62, color="#e0ecf4", alpha=0.75, zorder=0)
    for sc_name, col, mkr, lbl in styles:
        g = ind[ind["scenario"] == sc_name].sort_values("I_E_over_I_pres")
        ax.semilogy(g["I_E_over_I_pres"], g["B_crit_10kK_g105_mono_kG"], f"-{mkr}", color=col, lw=1.9, ms=5.0,
                    label=lbl + r" ($\gamma=1.05$, mono)")
        ax.semilogy(g["I_E_over_I_pres"], g["B_crit_10kK_g105_dip_kG"], f"--{mkr}", color=col, lw=1.3, ms=4.2, alpha=0.8)
        g115 = g[np.isfinite(g["B_crit_10kK_g115_mono_kG"])]
        if len(g115) > 0:
            ax.semilogy(g115["I_E_over_I_pres"], g115["B_crit_10kK_g115_mono_kG"], mkr, color=col,
                        ms=8.0, mfc="white", mew=2.0, zorder=6)
    ax.plot([], [], "k--", lw=1.3, label=r"Dashed: $\gamma=1.05$ dipole (MP08)")
    ax.plot([], [], "ko", mfc="white", mew=2.0, ms=7.0, label=r"Open: finite $\gamma=1.15$ monopole ($I_\oplus < I_{\rm cross}$)")
    ax.axhline(8.0, color="#555555", ls="-.", lw=1.4, label=r"Mullen & Gammie (2020) $B_\phi=8$ kG")
    ax.set_xlabel(r"Proto-Earth moment of inertia $I_\oplus / I_{\oplus,\rm present}$")
    ax.set_ylabel(r"Critical open poloidal field $B_{p,\rm crit}$ (kG, $\alpha=0.05$)")
    ax.set_title(r"(b) $B_{p,\rm crit}$ vs $I_\oplus$ ($\alpha=0.05$, $T_{\rm BL}=10$ kK, enthalpy cap)")
    ax.set_xlim(0.94, 2.82)
    ax.set_ylim(5.0, 2.2e3)
    ax.legend(fontsize=6.6, loc="center right", bbox_to_anchor=(0.99, 0.36), frameon=True)
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig5_inertia_dependence.png"))
    plt.close(fig)


def main() -> None:
    lf = compute_L_floor_table()
    import csv
    with open(os.path.join(HERE, "l_floor_table.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(lf[0].keys()))
        w.writeheader()
        w.writerows(lf)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("=== Analytic L_floor table (B -> inf) ===")
    print(pd.DataFrame(lf)[["scenario", "R_BL_RE", "I_E_over_I_pres", "P_E0_hr", "case", "f_quench", "P_quench_hr", "L_floor_LEM", "T_crit_1LEM_K", "can_reach_LEM"]].to_string(index=False))
    print("\nWrote fig1..fig5 and l_floor_table.csv")


if __name__ == "__main__":
    main()
