#!/usr/bin/env python3
"""
verify_identities_and_eos.py

PC-003020: Measurable differences between local optical force laws in dielectric liquids.

Part 1: Symbolic (SymPy) and exact 3D Maxwell-solution numerical verification of
        momentum, force, stress, and power balances across competing force laws:
        - Vacuum-form Lorentz (Vac)
        - Vacuum-form Lorentz + binding-energy & electrostrictive material stress (Vac+Bind)
        - Minkowski (M)
        - Abraham (A)
        - Einstein-Laub (EL) / Microscopic Ampere (MA) / Chu dipole (Chu-d)
        - Helmholtz with Clausius-Mossotti / Lorentz-Lorenz local field + Abraham (H-LL)
        - Helmholtz with empirical density derivative + Abraham (H-emp)
        - Exact gauge-equivalence vs gauge-invariant separation
        - Cycle-averaged C=0 vs C=2 azimuthal decomposition of a linearly polarized beam
        - Static normal-incidence surface pressure cancellation of gamma_e
        - Lossy / nonlinear power-work inconsistency check (at rest)

Part 2: Empirical electrostriction coupling constants gamma_e = rho * (d eps_r / d rho)
        extracted directly from opened primary reference data:
        - IAPWS R9-97 official formulation for liquid water (4.0 C, 25.0 C; 532, 587.6, 632.8 nm)
        - Waxler & Weir (1963), J. Res. Natl. Bur. Stand. A 67A, 163-171, Tables 1-3
          (benzene, carbon tetrachloride, water at 24.80 C, 34.50 C, 54.34 C; 587.562 nm)
        - Comparison with Astrath et al. (2023), Photoacoustics 29, 100445, Table A.1
        - Parametric comparison for liquid CS2 (n = 1.5885 at 1550 nm from arXiv:2603.25472)

All outputs written to submission/PC-003020/data/identities_and_eos.json.
"""

import json
import os
import numpy as np
import sympy as sp

OUT_DIR = os.path.join(os.path.dirname(__file__), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def run_symbolic_checks():
    x, y, z, t = sp.symbols("x y z t", real=True)
    eps0, mu0 = sp.symbols("eps0 mu0", positive=True)
    c = 1 / sp.sqrt(eps0 * mu0)
    er = sp.Function("er")(x, y, z)
    ge = sp.Function("ge")(x, y, z)
    Ex, Ey, Ez = [sp.Function(s)(x, y, z, t) for s in ("Ex", "Ey", "Ez")]
    Hx, Hy, Hz = [sp.Function(s)(x, y, z, t) for s in ("Hx", "Hy", "Hz")]
    E = sp.Matrix([Ex, Ey, Ez])
    H = sp.Matrix([Hx, Hy, Hz])
    D = eps0 * er * E
    B = mu0 * H
    P = eps0 * (er - 1) * E
    coords = [x, y, z]
    I3 = sp.eye(3)

    def div_T(T):
        return sp.Matrix([sum(sp.diff(T[i, j], coords[j]) for j in range(3)) for i in range(3)])

    def grad(s):
        return sp.Matrix([sp.diff(s, ci) for ci in coords])

    def mat_zero(M):
        return all(sp.simplify(sp.expand(el)) == 0 for el in M)

    E2 = E.dot(E)
    H2 = H.dot(H)

    T_vac = eps0 * (E * E.T - sp.Rational(1, 2) * E2 * I3) + mu0 * (H * H.T - sp.Rational(1, 2) * H2 * I3)
    g_vac = eps0 * E.cross(B)
    T_M = E * D.T + H * B.T - sp.Rational(1, 2) * (E.dot(D) + H.dot(B)) * I3
    g_M = D.cross(B)
    T_A = T_M
    g_A = E.cross(H) / c**2
    T_H = T_M + sp.Rational(1, 2) * eps0 * ge * E2 * I3
    g_H = g_A
    T_EL = E * D.T + H * B.T - sp.Rational(1, 2) * (eps0 * E2 + mu0 * H2) * I3
    g_EL = g_A

    # Note: for isotropic nonmagnetic media, T_Chu-d = T_EL and T_Chu-c = T_vac; g_Chu = g_A = g_vac
    T_bind_H = (
        sp.Rational(1, 2) * (E * P.T + P * E.T)
        - sp.Rational(1, 2) * E.dot(P) * I3
        + sp.Rational(1, 2) * eps0 * ge * E2 * I3
    )

    checks = {
        "T_M_minus_T_vac_eq_EP_minus_half_EdotP_I": mat_zero(
            T_M - T_vac - (E * P.T - sp.Rational(1, 2) * E.dot(P) * I3)
        ),
        "T_EL_minus_T_vac_eq_E_outer_P": mat_zero(T_EL - T_vac - E * P.T),
        "T_H_minus_T_vac_eq_bind_plus_es": mat_zero(T_H - T_vac - T_bind_H),
        "T_EL_minus_T_M_eq_half_PdotE_I": mat_zero(
            T_EL - T_M - sp.Rational(1, 2) * P.dot(E) * I3
        ),
        "T_H_minus_T_A_eq_half_eps0_ge_E2_I": mat_zero(
            T_H - T_A - sp.Rational(1, 2) * eps0 * ge * E2 * I3
        ),
        "f_EL_minus_f_A_eq_half_grad_PdotE": mat_zero(
            div_T(T_EL - T_A) - sp.diff(g_EL - g_A, t) - sp.Rational(1, 2) * grad(P.dot(E))
        ),
        "f_H_minus_f_A_eq_half_grad_eps0_ge_E2": mat_zero(
            div_T(T_H - T_A) - sp.diff(g_H - g_A, t) - sp.Rational(1, 2) * grad(eps0 * ge * E2)
        ),
        "f_H_minus_f_EL_eq_half_grad_diff": mat_zero(
            div_T(T_H - T_EL)
            - sp.diff(g_H - g_EL, t)
            - sp.Rational(1, 2) * grad(eps0 * (ge - (er - 1)) * E2)
        ),
        "f_A_minus_f_M_eq_abraham_term": mat_zero(
            div_T(T_A - T_M)
            - sp.diff(g_A - g_M, t)
            - (er - 1) / c**2 * sp.diff(E.cross(H), t)
        ),
        "g_M_minus_g_A_eq_P_cross_B": mat_zero(g_M - g_A - P.cross(B)),
        "g_A_eq_g_vac_nonmagnetic": mat_zero(g_A - g_vac),
        "u_M_minus_u_vac_eq_half_EdotP": (
            sp.simplify(
                sp.Rational(1, 2) * (E.dot(D) + H.dot(B))
                - sp.Rational(1, 2) * (eps0 * E2 + mu0 * H2)
                - sp.Rational(1, 2) * E.dot(P)
            )
            == 0
        ),
    }

    # Check static normal-incidence surface traction cancellation of gamma_e:
    # Surface normal z, E = (E_par, 0, 0), equilibrium bulk p0 = p_amb + (1/2) eps0 ge E_par^2
    p_amb, Epar = sp.symbols("p_amb Epar", real=True)
    p0_eq = p_amb + sp.Rational(1, 2) * eps0 * ge * Epar**2
    sigma_zz_liq = -p0_eq + sp.Rational(1, 2) * eps0 * ge * Epar**2 - sp.Rational(1, 2) * eps0 * er * Epar**2
    sigma_zz_air = -p_amb - sp.Rational(1, 2) * eps0 * Epar**2
    checks["static_normal_surface_jump_gamma_e_independent"] = (
        sp.simplify(sigma_zz_air - sigma_zz_liq - sp.Rational(1, 2) * eps0 * (er - 1) * Epar**2) == 0
    )

    # Check nonlinear/lossy power balance at rest: P_M = P_A = (1/2)(E.dP/dt - P.dE/dt)
    alpha_nl, E0, omega, phi = sp.symbols("alpha_nl E0 omega phi", real=True)
    Et = E0 * sp.sin(omega * t)
    Pt_nl = alpha_nl * Et**3
    P_vac_nl = Et * sp.diff(Pt_nl, t)
    P_M_nl = P_vac_nl - sp.diff(sp.Rational(1, 2) * Et * Pt_nl, t)
    checks["nonlinear_P_M_nonzero_at_rest"] = (
        sp.simplify(P_M_nl - sp.Rational(1, 2) * (Et * sp.diff(Pt_nl, t) - Pt_nl * sp.diff(Et, t))) == 0
        and sp.simplify(P_M_nl) != 0
    )
    Et_loss = E0 * sp.cos(omega * t)
    Pt_loss = eps0 * (er - 1) * E0 * sp.cos(omega * t - phi)
    P_M_loss_avg = sp.integrate(
        Et_loss * sp.diff(Pt_loss, t) - sp.diff(sp.Rational(1, 2) * Et_loss * Pt_loss, t),
        (t, 0, 2 * sp.pi / omega),
    ) / (2 * sp.pi / omega)
    checks["lossy_cycle_avg_P_M_eq_heat"] = (
        sp.simplify(P_M_loss_avg - sp.Rational(1, 2) * omega * eps0 * (er - 1) * E0**2 * sp.sin(phi)) == 0
    )

    # Check smooth transition-layer Gauss-law integration of f_MA: yields geometric mean P_lit identically
    Et_if, Dz_if, e1_if, e2_if = sp.symbols("Et_if Dz_if e1_if e2_if", positive=True)
    er_z = sp.Function("er_z")(z)
    Ez_z = Dz_if / (eps0 * er_z)
    f_MA_z = (
        -sp.Rational(1, 2) * eps0 * (Et_if**2 + Ez_z**2) * sp.diff(er_z, z)
        + sp.Rational(1, 2) * sp.diff(eps0 * (er_z - 1) * (Et_if**2 + Ez_z**2), z)
    )
    er_s = sp.symbols("er_s", positive=True)
    int_f_MA = sp.simplify(sp.integrate(sp.simplify(f_MA_z.subs({sp.diff(er_z, z): 1, er_z: er_s})), (er_s, e1_if, e2_if)))
    Ez1_if, Ez2_if = Dz_if / (eps0 * e1_if), Dz_if / (eps0 * e2_if)
    dp_eq_MA = sp.Rational(1, 2) * eps0 * ((e2_if - 1) * (Et_if**2 + Ez2_if**2) - (e1_if - 1) * (Et_if**2 + Ez1_if**2))
    P_lit_if = sp.Rational(1, 2) * eps0 * (e2_if - e1_if) * (Et_if**2 + Ez1_if * Ez2_if)
    checks["smooth_layer_f_MA_eq_geometric_mean_P_lit"] = (
        sp.simplify(dp_eq_MA - int_f_MA - P_lit_if) == 0
    )

    assert all(checks.values()), f"Symbolic check failed: {checks}"
    return checks


def run_numerical_3d_maxwell_check():
    """Verify exact local force/power identities on a non-trivial 3D multi-wave Maxwell solution."""
    er_v = 1.774
    n_v = np.sqrt(er_v)
    ge_v = 0.862
    # Exact superposition of 3 plane waves in units eps0 = mu0 = c = 1
    waves = [
        (np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0]), 1.30, 0.70, 0.10),
        (np.array([np.sin(0.70), 0.0, np.cos(0.70)]), np.array([0.0, 1.0, 0.0]), 1.10, 0.50, 1.20),
        (np.array([0.0, np.sin(-0.60), np.cos(-0.60)]), np.array([1.0, 0.0, 0.0]), 1.50, 0.40, 2.30),
    ]

    def field_EH(r, tt):
        Ev = np.zeros(3)
        Hv = np.zeros(3)
        for kh, ep, oma, amp, ph in waves:
            phi = n_v * oma * np.dot(kh, r) - oma * tt + ph
            Ev += amp * ep * np.cos(phi)
            Hv += amp * n_v * np.cross(kh, ep) * np.cos(phi)
        return Ev, Hv

    def all_tensors(r, tt):
        E, H = field_EH(r, tt)
        D = er_v * E
        B = H
        P = (er_v - 1.0) * E
        E2 = float(np.dot(E, E))
        H2 = float(np.dot(H, H))
        I3 = np.eye(3)
        T_vac = np.outer(E, E) + np.outer(H, H) - 0.5 * (E2 + H2) * I3
        T_M = np.outer(E, D) + np.outer(H, B) - 0.5 * (np.dot(E, D) + np.dot(H, B)) * I3
        T_H = T_M + 0.5 * ge_v * E2 * I3
        T_EL = np.outer(E, D) + np.outer(H, B) - 0.5 * (E2 + H2) * I3
        S = np.cross(E, H)
        return dict(
            E=E, H=H, D=D, B=B, P=P, S=S,
            T_vac=T_vac, T_M=T_M, T_A=T_M, T_H=T_H, T_EL=T_EL,
            g_vac=S, g_A=S, g_M=np.cross(D, B), g_H=S, g_EL=S,
            u_vac=0.5 * (E2 + H2), u_M=0.5 * (np.dot(E, D) + np.dot(H, B)),
        )

    r0 = np.array([0.30, -0.20, 0.50])
    t0 = 0.40
    h = 1e-6

    def force_from_tensor(Tkey, gkey):
        dT = np.zeros(3)
        for j in range(3):
            ej = np.zeros(3)
            ej[j] = h
            dT += (all_tensors(r0 + ej, t0)[Tkey][:, j] - all_tensors(r0 - ej, t0)[Tkey][:, j]) / (2 * h)
        dg = (all_tensors(r0, t0 + h)[gkey] - all_tensors(r0, t0 - h)[gkey]) / (2 * h)
        return dT - dg

    def power_from_tensor(ukey):
        du = (all_tensors(r0, t0 + h)[ukey] - all_tensors(r0, t0 - h)[ukey]) / (2 * h)
        divS = 0.0
        for j in range(3):
            ej = np.zeros(3)
            ej[j] = h
            divS += (all_tensors(r0 + ej, t0)["S"][j] - all_tensors(r0 - ej, t0)["S"][j]) / (2 * h)
        return -(du + divS)

    d0 = all_tensors(r0, t0)
    dE = np.stack(
        [(all_tensors(r0 + h * np.eye(3)[j], t0)["E"] - all_tensors(r0 - h * np.eye(3)[j], t0)["E"]) / (2 * h)
         for j in range(3)],
        axis=1,
    )
    dPdt = (all_tensors(r0, t0 + h)["P"] - all_tensors(r0, t0 - h)["P"]) / (2 * h)
    dBdt = (all_tensors(r0, t0 + h)["B"] - all_tensors(r0, t0 - h)["B"]) / (2 * h)
    dSdt = (all_tensors(r0, t0 + h)["S"] - all_tensors(r0, t0 - h)["S"]) / (2 * h)
    gradE2 = 2.0 * (dE.T @ d0["E"])
    divP = (er_v - 1.0) * np.trace(dE)

    f_vac = force_from_tensor("T_vac", "g_vac")
    f_M = force_from_tensor("T_M", "g_M")
    f_A = force_from_tensor("T_A", "g_A")
    f_H = force_from_tensor("T_H", "g_H")
    f_EL = force_from_tensor("T_EL", "g_EL")

    f_Ab = (er_v - 1.0) * dSdt
    f_vac_bulk_id = 0.5 * (er_v - 1.0) * gradE2 - (dE @ d0["P"]) + f_Ab
    f_vac_lorentz = -divP * d0["E"] + np.cross(dPdt, d0["B"])
    f_EL_dipole = (dE @ d0["P"]) + np.cross(dPdt, d0["B"])
    f_MA = 0.5 * (er_v - 1.0) * gradE2 + f_Ab
    f_H_ref = 0.5 * ge_v * gradE2 + f_Ab

    errs = {
        "max_err_f_vac_minus_lorentz": float(np.max(np.abs(f_vac - f_vac_lorentz))),
        "max_err_f_vac_minus_aniso_id": float(np.max(np.abs(f_vac - f_vac_bulk_id))),
        "max_err_f_M_minus_zero": float(np.max(np.abs(f_M))),
        "max_err_f_A_minus_f_Ab": float(np.max(np.abs(f_A - f_Ab))),
        "max_err_f_H_minus_f_H_plus_Ab": float(np.max(np.abs(f_H - f_H_ref))),
        "max_err_f_EL_minus_dipole": float(np.max(np.abs(f_EL - f_EL_dipole))),
        "max_err_f_EL_minus_f_MA": float(np.max(np.abs(f_EL - f_MA))),
        "max_err_P_cross_dBdt_id": float(
            np.max(np.abs(np.cross(d0["P"], dBdt) - (dE @ d0["P"] - 0.5 * (er_v - 1.0) * gradE2)))
        ),
        "err_P_vac_minus_EdotdPdt": float(abs(power_from_tensor("u_vac") - np.dot(d0["E"], dPdt))),
        "err_P_M_minus_zero": float(abs(power_from_tensor("u_M"))),
        "norm_f_vac_minus_f_Ab": float(np.linalg.norm(f_vac - f_Ab)),
        "norm_f_H_minus_f_MA": float(np.linalg.norm(f_H - f_MA)),
    }
    for k, v in errs.items():
        if "err" in k:
            assert v < 1e-9, f"{k} = {v}"
    return errs


def model_predictions(n):
    er = n**2
    return {
        "MA_EL_ChuD": float(er - 1.0),
        "Helmholtz_LL": float((er - 1.0) * (er + 2.0) / 3.0),
        "Gladstone_Dale": float(2.0 * n * (n - 1.0)),
        "Boettcher_cavity_2506_01993": float(er * (er - 1.0) * (2.0 * er + 1.0) / (2.0 * er**2 + 1.0)),
    }


def iapws_water_analysis():
    """Exact IAPWS R9-97 formulation for liquid water (Eq. 1, Table 1 of R9-97.pdf)."""
    a0, a1, a2, a3 = 0.244257733, 9.74634476e-3, -3.73234996e-3, 2.68678472e-4
    a4, a5, a6, a7 = 1.58920570e-3, 2.45934259e-3, 0.900704920, -1.66626219e-2
    lUV, lIR = 0.2292020, 5.432937

    def n_iapws(lam_um, T_C, rho_kgm3):
        l = lam_um / 0.589
        T = (T_C + 273.15) / 273.15
        r = rho_kgm3 / 1000.0
        rhs = (
            a0 + a1 * r + a2 * T + a3 * l**2 * T
            + a4 / l**2 + a5 / (l**2 - lUV**2) + a6 / (l**2 - lIR**2) + a7 * r**2
        )
        f = r * rhs
        return float(np.sqrt((1.0 + 2.0 * f) / (1.0 - f)))

    # Standard water thermophysical properties (rho, c_s, beta, c_p) at 1 bar
    # At 25.0 C: Wagner & Pruss / IAPWS-95 standard values (cross-checked against PMC9826844 Table A.1)
    states = [
        ("water_25C_532nm", 0.5320, 25.0, 997.048, 1496.7, 2.57e-4, 4181.3),
        ("water_25C_587.6nm", 0.587562, 24.8, 997.097, 1496.1, 2.55e-4, 4181.3),
        ("water_25C_632.8nm", 0.6328, 25.0, 997.048, 1496.7, 2.57e-4, 4181.3),
        ("water_4C_532nm", 0.5320, 4.0, 999.972, 1421.6, 0.00e-4, 4205.5),
        ("water_4C_632.8nm", 0.6328, 4.0, 999.972, 1421.6, 0.00e-4, 4205.5),
    ]
    rows = []
    for label, lam, T_C, rho, cs, beta, cp in states:
        n = n_iapws(lam, T_C, rho)
        dl = 1e-5
        ng = n - lam * (n_iapws(lam + dl, T_C, rho) - n_iapws(lam - dl, T_C, rho)) / (2 * dl)
        dr = 1e-5
        ge_T = (n_iapws(lam, T_C, rho * (1 + dr))**2 - n_iapws(lam, T_C, rho * (1 - dr))**2) / (2 * dr)
        dT = 1e-3
        dndT_rho = (n_iapws(lam, T_C + dT, rho) - n_iapws(lam, T_C - dT, rho)) / (2 * dT)
        dTdrho_S = (T_C + 273.15) * beta * cs**2 / cp
        ge_S = ge_T + 2.0 * n * dndT_rho * dTdrho_S
        kappa_S = 1.0 / (rho * cs**2)
        cp_over_cv = 1.0 + (T_C + 273.15) * beta**2 * cs**2 / cp
        kappa_T = cp_over_cv * kappa_S
        dndp_T = ge_T / (2.0 * n) * kappa_T
        dndp_S = ge_S / (2.0 * n) * kappa_S
        dndT_p = dndT_rho - beta * ge_T / (2.0 * n)
        mods = model_predictions(n)
        rel_S = {k: float(100.0 * (v / ge_S - 1.0)) for k, v in mods.items()}
        rows.append({
            "label": label, "lambda_um": lam, "T_C": T_C, "rho_kgm3": rho,
            "c_s_ms": cs, "beta_Kinv": beta, "c_p_JkgK": cp,
            "n": n, "n_g": ng, "disp_Ab_factor": float((n * ng - 1.0) / (n**2 - 1.0)),
            "gamma_e_T": float(ge_T), "gamma_e_S": float(ge_S),
            "kappa_T_PaInv": float(kappa_T), "kappa_S_PaInv": float(kappa_S),
            "cp_over_cv": float(cp_over_cv),
            "dn_dp_T_PaInv": float(dndp_T), "dn_dp_S_PaInv": float(dndp_S),
            "dn_dT_p_Kinv": float(dndT_p), "dn_dT_rho_Kinv": float(dndT_rho),
            "models": mods, "rel_err_vs_gamma_e_S_pct": rel_S,
        })
    return rows


def waxler_weir_1963_analysis():
    """
    Primary experimental data transcribed directly from scanned Tables 1, 2, and 3
    of Waxler & Weir (1963), J. Res. Natl. Bur. Stand. A 67A(2), 163-171 (lambda = 587.562 nm).
    Uncertainty reported by authors: sigma_n = 5e-5 (+/-1e-4 reproducibility), sigma_v = 5e-5 cm^3/g.
    """
    raw = [
        ("Benzene", 24.80,
         [1.0, 250.1, 489.0, 666.1],
         [1.49859, 1.51031, 1.51982, 1.52593],
         [1.14433, 1.11973, 1.10057, 1.08828]),
        ("Benzene", 34.50,
         [1.0, 246.2, 484.8, 757.2, 1107.7],
         [1.49221, 1.50438, 1.51445, 1.52418, 1.53489],
         [1.15805, 1.13187, 1.11138, 1.09192, 1.07112]),
        ("Benzene", 54.34,
         [1.0, 274.5, 484.4, 770.2, 1124.5],
         [1.47910, 1.49422, 1.50382, 1.51478, 1.52633],
         [1.18757, 1.15350, 1.13305, 1.11014, 1.08705]),
        ("CCl4", 24.80,
         [1.0, 276.9, 523.6, 797.4, 1116.7],
         [1.45791, 1.47089, 1.48037, 1.48934, 1.49847],
         [0.63093, 0.61486, 0.60347, 0.59299, 0.58276]),
        ("CCl4", 34.50,
         [1.0, 255.4, 480.9, 756.1, 1119.9],
         [1.45197, 1.46481, 1.47426, 1.48381, 1.49441],
         [0.63855, 0.62234, 0.61094, 0.59948, 0.58710]),
        ("CCl4", 54.34,
         [1.0, 248.7, 452.7, 751.9, 1059.2],
         [1.44067, 1.45493, 1.46428, 1.47616, 1.48617],
         [0.65496, 0.63623, 0.62423, 0.61006, 0.59830]),
        ("Water", 24.80,
         [1.0, 259.6, 463.6, 762.8, 1108.6],
         [1.33293, 1.33652, 1.33942, 1.34322, 1.34747],
         [1.00288, 0.99152, 0.98318, 0.97180, 0.95973]),
        ("Water", 34.50,
         [1.0, 259.3, 480.9, 799.2, 1110.0],
         [1.33177, 1.33531, 1.33832, 1.34228, 1.34588],
         [1.00580, 0.99463, 0.98572, 0.97385, 0.96318]),
        ("Water", 54.34,
         [1.0, 241.6, 489.7, 785.1, 1127.7],
         [1.32866, 1.33192, 1.33517, 1.33883, 1.34274],
         [1.01415, 1.00372, 0.99371, 0.98267, 0.97089]),
    ]
    rng = np.random.default_rng(42)
    rows = []
    for liq, T_C, P_bar, n_arr, v_arr in raw:
        P = np.array(P_bar, dtype=float)
        n = np.array(n_arr, dtype=float)
        v = np.array(v_arr, dtype=float)
        rho = 1000.0 / v  # kg/m^3
        x = np.log(rho / rho[0])
        er = n**2
        # Quadratic fit er(x) = c0 + c1 x + c2 x^2 (slope at 1 bar is c1)
        c2, c1, c0 = np.polyfit(x, er, 2)
        resid_er = er - (c0 + c1 * x + c2 * x**2)
        ge_2pt = (er[1] - er[0]) / (x[1] - x[0])
        # Monte Carlo uncertainty propagation from author-reported sigma_n = 5e-5, sigma_v = 5e-5 mL/g
        mc = np.empty(4000)
        for k in range(4000):
            nk = n + rng.normal(0, 5e-5, size=n.shape)
            vk = v + rng.normal(0, 5e-5, size=v.shape)
            xk = np.log(vk[0] / vk)
            mc[k] = np.polyfit(xk, nk**2, 2)[1]
        sigma_ge = float(np.std(mc))
        # Also fit cubic when 5 points exist to gauge truncation sensitivity
        ge_lin = float(np.polyfit(x, er, 1)[0])
        ge_cub = float(np.polyfit(x, er, 3)[2]) if len(P) >= 5 else float("nan")
        # Isothermal compressibility at 1 bar via quadratic fit in ln(v) vs P
        cp = np.polyfit(P - P[0], np.log(v), 2)
        kappa_T = float(-cp[1] * 1e-5)
        cn = np.polyfit(P - P[0], n, 2)
        dn_dp_T = float(cn[1] * 1e-5)
        mods = model_predictions(float(n[0]))
        rel = {k: float(100.0 * (val / c1 - 1.0)) for k, val in mods.items()}
        rows.append({
            "liquid": liq, "T_C": T_C, "lambda_um": 0.587562,
            "n0": float(n[0]), "rho0_kgm3": float(rho[0]),
            "kappa_T_PaInv": kappa_T, "dn_dp_T_PaInv": dn_dp_T,
            "gamma_e_T_quad": float(c1), "sigma_ge_MC": sigma_ge,
            "gamma_e_T_2pt": float(ge_2pt), "gamma_e_T_lin": ge_lin,
            "gamma_e_T_cub": ge_cub,
            "rms_resid_n": float(np.sqrt(np.mean((resid_er / (2 * n)) ** 2))),
            "models": mods, "rel_err_vs_emp_pct": rel,
        })
    return rows


def astrath_2023_comparison(iapws_rows):
    """
    Quantify exact amplitude ratios in Astrath et al. (2023), Photoacoustics 29, 100445 (PMC9826844),
    where pump = 532 nm, probe = 632.8 nm, fused-silica cuvette (n_g = 1.458).
    """
    by_label = {r["label"]: r for r in iapws_rows}
    table_a1 = {
        "25C": dict(dn_dp=1.40e-10, dn_dT=-96e-6, cs=1481.0, beta=261e-6, rho=998.0,
                    pump="water_25C_532nm", probe="water_25C_632.8nm"),
        "4C": dict(dn_dp=1.68e-10, dn_dT=-15e-6, cs=1423.0, beta=5e-6, rho=999.0,
                   pump="water_4C_532nm", probe="water_4C_632.8nm"),
    }
    n_g = 1.458
    out = {}
    for temp, cfg in table_a1.items():
        rp = by_label[cfg["pump"]]
        rpr = by_label[cfg["probe"]]
        n_w = rp["n"]
        # Air->water vs air->glass->water transmission factor (both coherent E^2 and incoherent power agree to 4 sig figs)
        t_aw_sq = (2.0 / (1.0 + n_w)) ** 2
        t_agw_sq = (2.0 / (1.0 + n_g) * 2.0 * n_g / (n_g + n_w)) ** 2
        cuvette_ratio = t_agw_sq / t_aw_sq
        T_aw = 4.0 * n_w / (1.0 + n_w) ** 2
        T_agw = (4.0 * n_g / (1.0 + n_g) ** 2) * (4.0 * n_g * n_w / (n_g + n_w) ** 2)
        incoherent_ratio = T_agw / T_aw

        ge_ma = n_w**2 - 1.0
        ge_ll = (n_w**2 - 1.0) * (n_w**2 + 2.0) / 3.0
        ge_emp_S = rp["gamma_e_S"]

        # Product controlling electrostrictive PIL signal amplitude proxy: gamma_e_force * (dn/dp)_probe
        # (Exact far-field PIL_t2p ratio and w_e shift exponent -1.564 computed in simulate_coupled_acoustics.py!)
        amp_astrath_MA = ge_ma * cfg["dn_dp"]
        amp_astrath_LL = ge_ll * cfg["dn_dp"]
        amp_selfcons_H_emp = ge_emp_S * rpr["dn_dp_S_PaInv"] * cuvette_ratio
        amp_selfcons_H_LL = ge_ll * rpr["dn_dp_S_PaInv"] * cuvette_ratio
        amp_selfcons_MA = ge_ma * rpr["dn_dp_S_PaInv"] * cuvette_ratio

        out[temp] = {
            "n_532": n_w,
            "cuvette_t_sq_ratio_agw_over_aw": float(cuvette_ratio),
            "cuvette_T_incoh_ratio_agw_over_aw": float(incoherent_ratio),
            "astrath_dn_dp_PaInv": cfg["dn_dp"],
            "iapws_dn_dp_S_632_PaInv": rpr["dn_dp_S_PaInv"],
            "dn_dp_ratio_iapws_over_astrath": float(rpr["dn_dp_S_PaInv"] / cfg["dn_dp"]),
            "gamma_e_MA_532": float(ge_ma),
            "gamma_e_LL_532": float(ge_ll),
            "gamma_e_emp_S_532": float(ge_emp_S),
            "ratio_LL_over_MA": float(ge_ll / ge_ma),
            "ratio_emp_S_over_MA": float(ge_emp_S / ge_ma),
            "PIL_amp_H_LL_over_Astrath_MA_same_dndp": float(amp_astrath_LL / amp_astrath_MA),
            "PIL_amp_selfcons_H_emp_over_Astrath_MA": float(amp_selfcons_H_emp / amp_astrath_MA),
            "PIL_amp_selfcons_H_LL_over_Astrath_MA": float(amp_selfcons_H_LL / amp_astrath_MA),
            "PIL_amp_selfcons_MA_over_Astrath_MA": float(amp_selfcons_MA / amp_astrath_MA),
            "note_waist_scaling": "See simulate_coupled_acoustics.py benchmark_A.astrath_2023_exact_pil_audit for exact PIL_t2p w_e exponent (-1.564) and root (do not use F0 ~ w_e^-4).",
        }
    return out


def main():
    sym_checks = run_symbolic_checks()
    num_checks = run_numerical_3d_maxwell_check()
    iapws = iapws_water_analysis()
    ww = waxler_weir_1963_analysis()
    astrath = astrath_2023_comparison(iapws)
    cs2_param = {
        "source": "arXiv:2603.25472 (Seiderer et al. 2026), ambient liquid CS2 at 1550 nm",
        "n": 1.5885,
        "models": model_predictions(1.5885),
        "ratio_LL_over_MA": float(
            model_predictions(1.5885)["Helmholtz_LL"] / model_predictions(1.5885)["MA_EL_ChuD"]
        ),
        "note": "Parametric model separation only; no empirical CS2 dn/dp from an opened primary paper included.",
    }
    # Also compute Waxler & Weir summary means and adiabatic shift bounds per liquid
    from scipy.optimize import curve_fit
    def _tait(P_d, v0, B, C):
        return v0 * (1.0 - C * np.log(1.0 + P_d / B))
    ww_raw_pts = {
        "CCl4": (np.array([1.0, 276.9, 523.6, 797.4, 1116.7]), np.array([0.63093, 0.61486, 0.60347, 0.59299, 0.58276]), 856.0),
        "Benzene": (np.array([1.0, 250.1, 489.0, 666.1]), np.array([1.14433, 1.11973, 1.10057, 1.08828]), 1738.0),
    }
    adiabatic_bounds = {}
    for liq, (Pb, va, cp_val) in ww_raw_pts.items():
        sub = [r for r in ww if r["liquid"] == liq]
        r0 = sub[0]
        popt, _ = curve_fit(_tait, Pb - 1.0, va, p0=[va[0], 1000.0, 0.0894])
        kT_tait = float(popt[2] / popt[1] * 1e-5)
        T_K = r0["T_C"] + 273.15
        shifts = {}
        for r1 in sub[1:]:
            beta = -np.log(r1["rho0_kgm3"] / r0["rho0_kgm3"]) / (r1["T_C"] - r0["T_C"])
            dndT_rho = ((r1["n0"] - r0["n0"]) - (r0["gamma_e_T_quad"] / (2.0 * r0["n0"])) * np.log(r1["rho0_kgm3"] / r0["rho0_kgm3"])) / (r1["T_C"] - r0["T_C"])
            denom = r0["rho0_kgm3"] * kT_tait * cp_val
            cp_cv = 1.0 / (1.0 - T_K * beta**2 / denom)
            ge_S = r0["gamma_e_T_quad"] + 2.0 * r0["n0"] * dndT_rho * (T_K * beta * cp_cv / denom)
            shifts[f"{r0['T_C']}->{r1['T_C']}C"] = {
                "beta_Kinv": float(beta), "cp_over_cv_tait": float(cp_cv),
                "dn_dT_rho_Kinv": float(dndT_rho),
                "dge_S_over_ge_T_pct": float(100.0 * (ge_S / r0["gamma_e_T_quad"] - 1.0)),
            }
        adiabatic_bounds[liq] = {"kappa_T_tait_PaInv": kT_tait, "cp_JkgK_std": cp_val, "shifts_from_24.8C": shifts}
        if liq == "CCl4":
            r1 = sub[1]
            beta = -np.log(r1["rho0_kgm3"] / r0["rho0_kgm3"]) / (r1["T_C"] - r0["T_C"])
            denom = r0["rho0_kgm3"] * kT_tait * cp_val
            cp_cv = 1.0 / (1.0 - T_K * beta**2 / denom)
            ge_S_hi = r0["gamma_e_T_quad"] + 2.0 * r0["n0"] * 4.8e-5 * (T_K * beta * cp_cv / denom)
            adiabatic_bounds[liq]["at_WW_v0.60_dndT_rho_4.8e-5"] = {
                "gamma_e_S": float(ge_S_hi),
                "dge_S_over_ge_T_pct": float(100.0 * (ge_S_hi / r0["gamma_e_T_quad"] - 1.0)),
                "MA_rel_err_pct": float(100.0 * (r0["models"]["MA_EL_ChuD"] / ge_S_hi - 1.0)),
                "H_LL_rel_err_pct": float(100.0 * (r0["models"]["Helmholtz_LL"] / ge_S_hi - 1.0)),
                "Cav_rel_err_pct": float(100.0 * (r0["models"]["Boettcher_cavity_2506_01993"] / ge_S_hi - 1.0)),
            }

    summary_ww = {}
    for liq in ("Water", "CCl4", "Benzene"):
        sub = [r for r in ww if r["liquid"] == liq]
        summary_ww[liq] = {
            m: {
                "mean_pct": float(np.mean([r["rel_err_vs_emp_pct"][m] for r in sub])),
                "min_pct": float(np.min([r["rel_err_vs_emp_pct"][m] for r in sub])),
                "max_pct": float(np.max([r["rel_err_vs_emp_pct"][m] for r in sub])),
            }
            for m in ("MA_EL_ChuD", "Helmholtz_LL", "Gladstone_Dale", "Boettcher_cavity_2506_01993")
        }

    result = {
        "symbolic_checks": sym_checks,
        "numerical_3d_maxwell_checks": num_checks,
        "iapws_r9_97_water": iapws,
        "waxler_weir_1963": ww,
        "waxler_weir_1963_summary_by_liquid": summary_ww,
        "waxler_weir_1963_adiabatic_bounds": adiabatic_bounds,
        "astrath_2023_comparison": astrath,
        "cs2_1550nm_parametric": cs2_param,
    }
    outpath = os.path.join(OUT_DIR, "identities_and_eos.json")
    with open(outpath, "w") as f:
        json.dump(result, f, indent=2)

    print("=== SYMBOLIC CHECKS: ALL PASSED ===", len(sym_checks))
    print("=== 3D MAXWELL CHECKS ===")
    for k, v in num_checks.items():
        print(f"  {k:34s}: {v:.3e}")
    print("\n=== IAPWS R9-97 WATER ===")
    for r in iapws:
        re = r["rel_err_vs_gamma_e_S_pct"]
        print(
            f"  {r['label']:18s} n={r['n']:.5f} ng={r['n_g']:.5f} "
            f"ge_T={r['gamma_e_T']:.4f} ge_S={r['gamma_e_S']:.4f} "
            f"dndp_S={r['dn_dp_S_PaInv']*1e10:.4f}e-10 "
            f"MA={re['MA_EL_ChuD']:+.1f}% LL={re['Helmholtz_LL']:+.1f}% "
            f"GD={re['Gladstone_Dale']:+.1f}% Cav={re['Boettcher_cavity_2506_01993']:+.1f}%"
        )
    print("\n=== WAXLER & WEIR (1963) TABLES 1-3 (587.562 nm) ===")
    for r in ww:
        re = r["rel_err_vs_emp_pct"]
        print(
            f"  {r['liquid']:7s} {r['T_C']:5.2f}C n0={r['n0']:.5f} "
            f"ge={r['gamma_e_T_quad']:.4f}+/-{r['sigma_ge_MC']:.4f} "
            f"(2pt:{r['gamma_e_T_2pt']:.4f}, cub:{r['gamma_e_T_cub']:.4f}) "
            f"rms_n={r['rms_resid_n']*1e5:.1f}e-5 | "
            f"MA={re['MA_EL_ChuD']:+.1f}% LL={re['Helmholtz_LL']:+.1f}% "
            f"GD={re['Gladstone_Dale']:+.1f}% Cav={re['Boettcher_cavity_2506_01993']:+.1f}%"
        )
    print("\n=== ASTRATH 2023 (PMC9826844) AMPLITUDE RATIO AUDIT ===")
    for temp, d in astrath.items():
        print(
            f"  Water {temp}: selfcons_H_emp/Astrath_MA (proxy) = {d['PIL_amp_selfcons_H_emp_over_Astrath_MA']:.4f}, "
            f"selfcons_H_LL/Astrath_MA = {d['PIL_amp_selfcons_H_LL_over_Astrath_MA']:.4f}, "
            f"T_agw/T_aw_incoh = {d['cuvette_T_incoh_ratio_agw_over_aw']:.4f}"
        )
    print("\n=== CS2 1550 nm PARAMETRIC (arXiv:2603.25472) ===")
    print(f"  n={cs2_param['n']}, MA={cs2_param['models']['MA_EL_ChuD']:.4f}, "
          f"LL={cs2_param['models']['Helmholtz_LL']:.4f}, LL/MA={cs2_param['ratio_LL_over_MA']:.4f}")
    print(f"\nSaved: {outpath}")


if __name__ == "__main__":
    main()
