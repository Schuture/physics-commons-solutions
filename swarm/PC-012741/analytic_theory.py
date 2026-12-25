"""Exact analytical criteria, Floquet periodic-steady-state, and reciprocal theorems for PC-012741."""

from __future__ import annotations

import numpy as np
from scipy.linalg import expm
from pde_solver import sg_matrix_single, _fb_bpm_operator


def steady_state_flux_single(P: float, L: float, Pe: float, c_cat: float, c_an: float = 0.0) -> float:
    """Exact steady-state advection-diffusion-migration flux J_an [mol/(m^2 s)].

    J_ss = (P / L) * [Pe * (c_cat * exp(Pe) - c_an) / (exp(Pe) - 1)].
    With c_an = 0: J_ss = (P * c_cat / L) * g(Pe), where g(p) = p / (1 - exp(-p)).
    """
    if abs(Pe) < 1e-6:
        g_pos = 1.0 + 0.5 * Pe + (Pe**2) / 12.0
        g_neg = 1.0 - 0.5 * Pe + (Pe**2) / 12.0
    elif Pe > 500.0:
        g_pos = Pe
        g_neg = 0.0
    elif Pe < -500.0:
        g_pos = 0.0
        g_neg = -Pe
    else:
        g_pos = Pe / (1.0 - np.exp(-Pe))
        g_neg = Pe / (np.exp(Pe) - 1.0)
    return (P / L) * (g_pos * c_cat - g_neg * c_an)


def g_peclet(Pe: float | np.ndarray) -> float | np.ndarray:
    """Exact crossover multiplier g(Pe) = Pe / (1 - exp(-Pe)), strictly convex on R."""
    scalar = np.isscalar(Pe)
    p = np.atleast_1d(np.asarray(Pe, dtype=float))
    out = np.empty_like(p)
    small = np.abs(p) < 1e-5
    lp = p > 500.0
    ln = p < -500.0
    mid = ~(small | lp | ln)
    if np.any(small):
        ps = p[small]
        out[small] = 1.0 + 0.5 * ps + (ps**2) / 12.0 - (ps**4) / 720.0
    if np.any(lp):
        out[lp] = p[lp]
    if np.any(ln):
        out[ln] = 0.0
    if np.any(mid):
        pm = p[mid]
        out[mid] = pm / (-np.expm1(-pm))
    return float(out[0]) if scalar else out


def steady_state_profile_single(x: np.ndarray, L: float, Pe: float, K: float, c_cat: float, c_an: float = 0.0) -> np.ndarray:
    """Exact steady-state internal concentration C(x) [mol/m^3 swollen mem]."""
    s = x / L
    if abs(Pe) < 1e-6:
        return K * (c_cat * (1.0 - s) + c_an * s)
    if Pe > 500.0:
        return K * (c_cat + (c_an - c_cat) * np.exp(-Pe * (1.0 - s)))
    if Pe < -500.0:
        return K * (c_an + (c_cat - c_an) * np.exp(Pe * s))
    frac = np.expm1(Pe * s) / np.expm1(Pe)
    return K * (c_cat * (1.0 - frac) + c_an * frac)


def steady_stored_inventory_and_night_loss(K: float, L: float, Pe: float, c_cat: float) -> dict[str, float]:
    """Exact stored mass M0 and nocturnal anode-loss/cathode-recovery (c_an=0, pure diffusion at night).

    By the exact Reciprocal Theorem:
      M_loss_night = int_0^L (x/L) C0(x) dx,  M_rec_night = M0 - M_loss_night.
    """
    if abs(Pe) < 1e-5:
        M0 = 0.5 * K * L * c_cat
        M_loss = (1.0 / 6.0) * K * L * c_cat
    elif Pe > 500.0:
        M0 = K * L * c_cat
        M_loss = 0.5 * K * L * c_cat
    elif Pe < -500.0:
        p = -Pe
        M0 = K * L * c_cat / p
        M_loss = K * L * c_cat / (p**2)
    else:
        ep = np.exp(Pe)
        expm1p = np.expm1(Pe)
        # int_0^1 (e^Pe - e^{Pe s})/(e^Pe - 1) ds = e^Pe/(e^Pe-1) - 1/Pe
        m_hat = ep / expm1p - 1.0 / Pe
        # int_0^1 s*(e^Pe - e^{Pe s})/(e^Pe - 1) ds = 0.5*e^Pe/(e^Pe-1) - (Pe*e^Pe - e^Pe + 1)/(Pe^2*(e^Pe-1))
        w_hat = 0.5 * ep / expm1p - (Pe * ep - expm1p) / (Pe**2 * expm1p)
        M0 = K * L * c_cat * m_hat
        M_loss = K * L * c_cat * w_hat
    return {
        "M0": float(M0),
        "M_loss_night": float(M_loss),
        "M_rec_night": float(M0 - M_loss),
        "frac_lost_night": float(M_loss / max(M0, 1e-30)),
    }


def jensen_ratio_diurnal_qs(Pe_avg: float, duty: float) -> float:
    """Exact quasi-steady (Fo_cyc >> 1) ratio J_cyc / J_steady at FIXED daily charge I_avg.

    J_cyc = D * J_ss(Pe_avg / D) + (1 - D) * J_ss(0),  strictly > J_ss(Pe_avg) for all Pe_avg != 0.
    """
    j_cyc = duty * float(g_peclet(Pe_avg / duty)) + (1.0 - duty) * 1.0
    j_ss = float(g_peclet(Pe_avg))
    return j_cyc / j_ss


def floquet_pss_square_wave(
    N: int,
    L: float,
    D_on: float, u_on: float, K_on: float,
    D_off: float, u_off: float, K_off: float,
    t_on: float, t_off: float,
    c_cat_on: float, c_cat_off: float,
    c_an: float = 0.0,
) -> dict[str, float | np.ndarray]:
    """Exact semi-analytical periodic steady state (PSS) via matrix exponential for square-wave cycling!

    Solves:
      dC/dt = A_on C + b_on   on [0, t_on)
      dC/dt = A_off C + b_off on [t_on, t_on + t_off)
    Enforces exact periodicity C(T_cyc) = C(0) via linear solve (I - E_off E_on) C(0) = ...
    Also integrates EXACTLY the cumulative anode and cathode fluxes over each sub-interval:
      int_0^t C(s) ds = A^{-1} (C(t) - C(0) - b * t).
    """
    def build_dense(D, u, K, cc):
        (sub, diag, sup), bc, ba, fc = sg_matrix_single(N, L, D, u, K)
        A = np.diag(diag) + np.diag(sub, -1) + np.diag(sup, 1)
        b = bc * cc + ba * c_an
        return A, b, fc

    A1, b1, fc1 = build_dense(D_on, u_on, K_on, c_cat_on)
    A2, b2, fc2 = build_dense(D_off, u_off, K_off, c_cat_off)

    E1 = expm(A1 * t_on)
    E2 = expm(A2 * t_off)
    I = np.eye(N)
    # Particular solutions: C_ss1 = -A1^-1 b1, C_ss2 = -A2^-1 b2
    C_ss1 = -np.linalg.solve(A1, b1)
    C_ss2 = -np.linalg.solve(A2, b2)
    p1 = (I - E1) @ C_ss1
    p2 = (I - E2) @ C_ss2
    # C(t_on) = E1 C(0) + p1
    # C(T)    = E2 (E1 C(0) + p1) + p2 = C(0)
    C0 = np.linalg.solve(I - E2 @ E1, E2 @ p1 + p2)
    C_on_end = E1 @ C0 + p1

    # Exact time-integrals int C(s) ds over ON and OFF subintervals
    int_C_on = np.linalg.solve(A1, (C_on_end - C0) - b1 * t_on)
    int_C_off = np.linalg.solve(A2, (C0 - C_on_end) - b2 * t_off)

    Q_an_on = float(fc1[0] * int_C_on[-1] + fc1[1] * c_an * t_on)
    Q_an_off = float(fc2[0] * int_C_off[-1] + fc2[1] * c_an * t_off)
    Q_cat_on = float(fc1[3] * c_cat_on * t_on + fc1[2] * int_C_on[0])
    Q_cat_off = float(fc2[3] * c_cat_off * t_off + fc2[2] * int_C_off[0])

    T_cyc = t_on + t_off
    return {
        "C_dawn": C0,
        "C_dusk": C_on_end,
        "Q_an_on": Q_an_on,
        "Q_an_off": Q_an_off,
        "Q_an_tot": Q_an_on + Q_an_off,
        "Q_cat_on": Q_cat_on,
        "Q_cat_off": Q_cat_off,
        "J_an_avg": (Q_an_on + Q_an_off) / T_cyc,
        "dark_share_of_loss": Q_an_off / max(Q_an_on + Q_an_off, 1e-30),
        "mass_closure_err": abs((Q_cat_on + Q_cat_off) - (Q_an_on + Q_an_off)) / max(Q_an_on + Q_an_off, 1e-30),
    }


def fb_bpm_trap_discharge_exact(PA: float, LA: float, PC: float, LC: float) -> float:
    """Exact asymptotic fraction of FB-BPM interfacial-trap inventory lost to anode at night."""
    gA = PA / LA
    gC = PC / LC
    return gC / (gA + gC)


def fb_bpm_sealed_hydraulic_balance(
    LA: float, LC: float,
    kappa_h_A: float, kappa_h_C: float,
    v_EO_A: float, v_EO_C: float,
) -> dict[str, float]:
    """Exact Model J2 sealed-edge hydraulic backflow velocity v_net and junction pressure Delta_P_J.

    v_EO_A > 0 (cathode -> junction), v_EO_C < 0 (anode -> junction).
    Hydraulic resistances R_h,k = L_k / kappa_h,k (where kappa_h is Darcy hydraulic permeability / mu).
    Enforcing v_A = v_EO_A - Delta_P_J / R_h_A == v_C = v_EO_C + Delta_P_J / R_h_C = v_net.
    """
    RhA = LA / kappa_h_A
    RhC = LC / kappa_h_C
    Delta_P_J = (v_EO_A - v_EO_C) * (RhA * RhC) / (RhA + RhC)
    v_net = (RhA * v_EO_A + RhC * v_EO_C) / (RhA + RhC)
    return {"v_net": float(v_net), "Delta_P_J": float(Delta_P_J), "Rh_A": float(RhA), "Rh_C": float(RhC)}


def fb_bpm_steady_flux_no_trap(
    LA: float, LC: float,
    DA: float, DC: float,
    KA: float, KC: float,
    uA: float, uC: float,
    c_cat: float, c_an: float = 0.0,
) -> dict[str, float]:
    """Exact steady-state flux and junction concentration c_J for FB-BPM with q_bleed=0."""
    PeA = uA * LA / DA
    PeC = uC * LC / DC

    def ab(P, L, Pe):
        if abs(Pe) < 1e-6:
            return (P / L) * (1.0 + 0.5 * Pe + Pe**2 / 12.0), (P / L) * (1.0 - 0.5 * Pe + Pe**2 / 12.0)
        if Pe > 500.0:
            return (P / L) * Pe, 0.0
        if Pe < -500.0:
            return 0.0, (P / L) * (-Pe)
        return (P / L) * Pe / (1.0 - np.exp(-Pe)), (P / L) * Pe / (np.exp(Pe) - 1.0)

    aA, bA = ab(KA * DA, LA, PeA)
    aC, bC = ab(KC * DC, LC, PeC)
    # aA * c_cat - bA * c_J = aC * c_J - bC * c_an
    c_J = (aA * c_cat + bC * c_an) / (bA + aC)
    J = aC * c_J - bC * c_an
    return {"J_ss": float(J), "c_J": float(c_J), "PeA": float(PeA), "PeC": float(PeC)}


def reciprocal_night_loss_fb_bpm(
    xA: np.ndarray, xC: np.ndarray,
    LA: float, LC: float,
    PA: float, PC: float,
    C_A0: np.ndarray, C_C0: np.ndarray,
    c_J0: float, cap_J: float,
) -> dict[str, float]:
    """Exact Reciprocal Theorem for arbitrary initial profile inside heterogeneous FB-BPM.

    w(x) = [int_0^x P(s)^-1 ds] / [LA/PA + LC/PC].
    """
    R_tot = LA / PA + LC / PC
    wA = (xA / PA) / R_tot
    wJ = (LA / PA) / R_tot
    wC = (LA / PA + (xC - LA) / PC) / R_tot
    dxA = LA / len(xA)
    dxC = LC / len(xC)
    M_loss = float(np.sum(wA * C_A0) * dxA + wJ * c_J0 * cap_J + np.sum(wC * C_C0) * dxC)
    M_tot = float(np.sum(C_A0) * dxA + c_J0 * cap_J + np.sum(C_C0) * dxC)
    return {"M_loss_exact": M_loss, "M_tot": M_tot, "w_J": float(wJ), "frac_lost": M_loss / max(M_tot, 1e-30)}
