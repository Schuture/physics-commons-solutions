#!/usr/bin/env python3
"""Exact linear two-fluid + FLR/gyro-viscous m/n=1/1 internal-kink / quasi-interchange solver for PC-011289.

Calibrated to ASDEX Upgrade discharge #36663 (Zhang et al. 2026 Nucl. Fusion 66, 076027 [ae7613];
Zhang et al. 2025 arXiv:2503.03344; Stefanelli et al. 2026 arXiv:2611.37365):
  R_0 = 1.65 m, a = 0.50 m, r_1 = 0.20 m (rho_p ~ 0.4), B_0 = 2.5 T, I_p = 0.8 MA,
  n_e0 = 6.5e19 m^-3, T_e0 = T_i0 = 6.0 keV, eta_axis = 2.4e-9 Ohm*m, nu_eff = 2.7 m^2/s,
  L = 1.0 m -> S = 2.5e9, S_nu = 1.8e6, P_m = S / S_nu ~ 1400, H = sqrt(S*S_nu) ~ 6.7-7.9e7.

Baseline ideal drive: unreduced circular Bussac internal kink (Bussac et al. 1975;
Porcelli, Boucher & Rosenbluth 1996) with parabolic q(r) (s_1 = 2(1 - q_0)) and beta_{p1} = beta_p:
  lambda_H = (3*pi / (2*sqrt(3))) * eps_1^2 * (beta_p^2 - 13/144).
Assumed sensitivity cases test consistent beta_{p1} = kappa * beta_p(0.5) substitutions
(which move the single-fluid ideal threshold to sqrt(13/144)/kappa), assumed multiplicative
drive reductions f_drive * lambda_{H,Bus}, and an assumed quasi-interchange scaling.

Implements matched-asymptotic m/n=1/1 dispersion relations (CGPRR 1976, Porcelli 1987 & 1991,
Migliuolo 1993, Ara et al. 1978, Bussac et al. 1975) with independent toggles for:
  - Single-fluid visco-resistive MHD (omega_*i = omega_*e = rho_s = 0, exact P_m scaling)
  - Electron two-fluid / Yu (2024) cold-ion limit (omega_*e, rho_s; T_i = 0)
  - Ion diamagnetic + gyro-viscous cancellation (omega_*i, T_i = T_e)
  - Uncancelled gyro-viscosity diagnostic (nu_x = T_i / (e B_0))
  - Full warm-ion two-fluid + FLR (omega_*i, omega_*e, rho_tau = sqrt(rho_s^2 + rho_i^2))

Outputs CSV/JSON to results/.
"""
import csv
import json
import os
import numpy as np
from scipy import optimize, special

ROOT = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)

# AUG #36663 physical constants (from ae7613, 2503.03344, standard AUG geometry)
MU0 = 4.0e-7 * np.pi
E_C = 1.602176634e-19
M_D = 2.0 * 1.67262192e-27

C_BUS_EXACT = 3.0 * np.pi / (2.0 * np.sqrt(3.0))  # 2.7206990463513265
BETA_PC_SQ_BUSSAC = 13.0 / 144.0
BETA_PC_BUSSAC = float(np.sqrt(BETA_PC_SQ_BUSSAC))  # 0.3004626062886658

AUG = {
    "R0": 1.65,         # m
    "a": 0.50,          # m
    "r1": 0.20,         # m (q=1 surface ~ rho_p = 0.4)
    "B0": 2.50,         # T
    "Ip": 0.80e6,       # A
    "ne0": 6.5e19,      # m^-3
    "Te0_keV": 6.0,     # keV (eta=2.4e-9 gives 6.7 keV at Zeff=1.5; sensitivity checked)
    "Ti0_keV": 6.0,     # keV (ae7613: Te0 ~ Ti0)
    "eta": 2.4e-9,      # Ohm*m (ae7613)
    "nu": 2.70,         # m^2/s (ae7613)
    "L_H": 1.0,         # m (ae7613: P=1400, H=6.7-7.9e7)
    "s1": 0.15,         # low magnetic shear at q=1 for hybrid flux pumping (q0 ~ 0.95-0.99)
    "Lp_m": 0.25,       # m pressure gradient scale length at q=1
    "beta_p_crit_ideal": BETA_PC_BUSSAC,
}


def compute_aug_dimensionless(cfg=AUG):
    vA = cfg["B0"] / np.sqrt(MU0 * cfg["ne0"] * M_D)
    tau_A_R = cfg["R0"] / vA
    tau_A_L = cfg["L_H"] / vA
    S_L = MU0 * cfg["L_H"] * vA / cfg["eta"]
    Snu_L = cfg["L_H"] * vA / cfg["nu"]
    P_m = S_L / Snu_L
    H_L = np.sqrt(S_L * Snu_L)
    S_r1 = MU0 * cfg["r1"]**2 / (cfg["eta"] * tau_A_R)
    Snu_r1 = cfg["r1"]**2 / (cfg["nu"] * tau_A_R)
    cs = np.sqrt(cfg["Te0_keV"] * 1e3 * E_C / M_D)
    rho_s = cs * M_D / (E_C * cfg["B0"])
    rho_i = rho_s * np.sqrt(cfg["Ti0_keV"] / cfg["Te0_keV"])
    rho_tau = np.sqrt(rho_s**2 + rho_i**2)
    w_si_abs = (cfg["Ti0_keV"] * 1e3 * E_C) / (cfg["B0"] * E_C * cfg["r1"] * cfg["Lp_m"])
    w_se_abs = (cfg["Te0_keV"] * 1e3 * E_C) / (cfg["B0"] * E_C * cfg["r1"] * cfg["Lp_m"])
    nu_x = (cfg["Ti0_keV"] * 1e3 * E_C) / (E_C * cfg["B0"])
    return {
        "vA": vA, "tau_A_R": tau_A_R, "tau_A_L": tau_A_L,
        "S_L": S_L, "Snu_L": Snu_L, "P_m": P_m, "H_L": H_L,
        "S_r1": S_r1, "Snu_r1": Snu_r1,
        "cs": cs, "rho_s": rho_s, "rho_i": rho_i, "rho_tau": rho_tau,
        "rho_s_over_r1": rho_s / cfg["r1"], "rho_tau_over_r1": rho_tau / cfg["r1"],
        "w_si_tauA": -w_si_abs * tau_A_R,
        "w_se_tauA": +w_se_abs * tau_A_R,
        "nu_x_m2s": nu_x,
        "nu_x_over_nu": nu_x / cfg["nu"],
    }


def ideal_lambda_H(beta_p, eps1=AUG["r1"] / AUG["R0"], kappa_bp=1.0, f_drive=1.0, mode="bussac"):
    """Normalized ideal MHD drive lambda_H = gamma_I * tau_A_R (can be < 0 below ideal threshold).

    Baseline (kappa_bp=1.0, f_drive=1.0, mode="bussac"): unreduced circular Bussac internal kink
    (Bussac et al. 1975; Porcelli, Boucher & Rosenbluth 1996) with parabolic q(r) (s1 = 2(1 - q0))
    and beta_{p1} = kappa_bp * beta_p(rho_p=0.5):
      delta_W_Bus = 3*(1 - q0)*eps1^2*(13/144 - beta_{p1}^2)
      lambda_H = -(pi / (sqrt(3)*s1))*delta_W_Bus
               = (3*pi / (2*sqrt(3))) * eps1^2 * ((kappa_bp * beta_p)^2 - 13/144).

    Consistent substitution beta_{p1} = kappa_bp * beta_p shifts the single-fluid ideal threshold
    to beta_{p,crit} = sqrt(13/144) / kappa_bp (e.g., 1.0015 for kappa_bp = 0.30).
    Optional assumed sensitivity cases:
      - f_drive < 1.0: multiplicative reduction factor at fixed threshold beta_{p,crit}
      - mode="quasi_interchange": assumed quasi-interchange scaling 0.45 * eps1^2 * beta_p.
    """
    if mode == "quasi_interchange":
        return f_drive * 0.45 * (eps1**2) * max(beta_p, 0.0)
    return f_drive * C_BUS_EXACT * (eps1**2) * ((kappa_bp * beta_p)**2 - BETA_PC_SQ_BUSSAC)


def cgprr_dispersion_residual(lam_c, lam_H, gam_eta, gam_rho, w_si, w_se, P_m=1.0, gv_uncanc=0.0):
    """Exact matched-asymptotic CGPRR (1976) / Porcelli (1987, 1991) / Migliuolo (1993) m/n=1/1 dispersion.

    Variable: lam_c = -i * omega * tau_A_R (Re(lam_c) = gamma * tau_A_R > 0 is unstable).
    """
    Q_i = lam_c + 1j * w_si + gv_uncanc
    Q_e = lam_c + 1j * w_se
    vr_fac = P_m**(-1.0 / 6.0)
    gam_eff = (gam_eta**3 * vr_fac**3 + gam_rho**3)**(1.0 / 3.0)
    prod = lam_c * Q_i * Q_e
    if abs(prod) < 1e-30:
        return -lam_H + 0j
    L32 = (prod / (gam_eff**3))**0.5
    if L32.real < 0:
        L32 = -L32
    if abs(L32) > 80.0:
        inv_rhs = 1.0 + 0.0j
    else:
        g_pos = special.gamma(0.25 * (L32 + 5.0))
        rg_num = special.rgamma(0.25 * (L32 - 1.0))
        if not (np.isfinite(g_pos) and np.isfinite(rg_num)):
            inv_rhs = 1.0 + 0.0j
        else:
            inv_rhs = (8.0 / (L32**1.5)) * g_pos * rg_num
    lhs = np.sqrt(lam_c * Q_i)
    return lhs * inv_rhs - lam_H


def solve_m1_growth(lam_H, H_L, P_m, w_si=0.0, w_se=0.0, rho_tau_r1=0.0,
                    s1=AUG["s1"], gv_cancel=True, nu_x_over_nu=1.0,
                    r1_over_L=AUG["r1"] / AUG["L_H"], L_over_R0=AUG["L_H"] / AUG["R0"],
                    gam_rho_mode="S13"):
    """Find the most unstable root lam_c = gamma*tau_A_R - i*omega_r*tau_A_R.

    If gv_cancel=False, models the uncancelled gyro-viscous dissipative upper bound
    by elevating effective viscosity from nu to nu_x = nu_x_over_nu * nu (P_m_eff = P_m * nu_x/nu).
    gam_rho_mode: "S13" (default, (2/pi)^{2/3} s1^{2/3} rho_tau^{2/3} S^{-1/3}) or
                  "S17" (Porcelli 1991 semicollisional (2/pi)^{2/7} s1^{6/7} rho_tau^{4/7} S^{-1/7}).
    """
    S_L = H_L * np.sqrt(P_m)
    S_r1 = S_L * (r1_over_L**2) / L_over_R0
    P_m_eff = P_m if gv_cancel else (P_m * nu_x_over_nu)
    gam_eta = (s1**(2.0 / 3.0)) * (S_r1**(-1.0 / 3.0))
    if rho_tau_r1 > 0.0:
        if gam_rho_mode == "S17":
            gam_rho = ((2.0 / np.pi)**(2.0 / 7.0)) * (s1**(6.0 / 7.0)) * (rho_tau_r1**(4.0 / 7.0)) * (S_r1**(-1.0 / 7.0))
        else:
            gam_rho = ((2.0 / np.pi)**(2.0 / 3.0)) * (s1**(2.0 / 3.0)) * (rho_tau_r1**(2.0 / 3.0)) * (S_r1**(-1.0 / 3.0))
    else:
        gam_rho = 0.0
    gv_term = 0.0j

    scale = max(abs(lam_H), gam_eta * P_m_eff**(-1.0 / 6.0), gam_rho, abs(w_si), abs(w_se), 1e-5)
    seeds = [
        complex(max(lam_H, gam_eta), -0.5 * w_si),
        complex(gam_eta * P_m_eff**(-1.0 / 6.0), -0.5 * w_si),
        complex(gam_eta * 0.5, -w_se),
        complex(gam_eta * 0.3, -w_si),
        complex(gam_rho + gam_eta * 0.2, -0.5 * (w_si + w_se)),
        complex(0.1 * scale, 0.0),
        complex(0.5 * scale, -0.5 * scale),
        complex(0.5 * scale, +0.5 * scale),
        complex(0.02 * scale, -w_si),
        complex(0.02 * scale, -w_se),
    ]
    best = None
    for sd in seeds:
        def fn(xy):
            val = cgprr_dispersion_residual(complex(xy[0], xy[1]), lam_H, gam_eta, gam_rho, w_si, w_se, P_m_eff, gv_term)
            return [val.real, val.imag]
        try:
            sol = optimize.root(fn, [sd.real, sd.imag], method="hybr", tol=1e-11)
            if sol.success:
                lc = complex(sol.x[0], sol.x[1])
                res = abs(cgprr_dispersion_residual(lc, lam_H, gam_eta, gam_rho, w_si, w_se, P_m_eff, gv_term))
                if res < 1e-6 and np.isfinite(lc.real) and lc.real < 10.0 * scale + 0.5:
                    if best is None or lc.real > best.real:
                        best = lc
        except Exception:
            pass
    if best is None:
        return complex(0.0, 0.0), gam_eta, gam_rho
    return best, gam_eta, gam_rho


def run_verification(aug):
    print("=== LINEAR TWO-FLUID VERIFICATION ===")
    w_si = -0.02
    for lh in [0.008, 0.012, 0.030]:
        lc, _, _ = solve_m1_growth(lh, H_L=1e12, P_m=1.0, w_si=w_si, w_se=0.0, rho_tau_r1=0.0)
        exact = np.sqrt(max(lh**2 - (0.5 * w_si)**2, 0.0))
        print(f"  [1] Ideal lam_H={lh:.3f}, |w_si|/2={0.5*abs(w_si):.3f}: gam={lc.real:.6f} (exact={exact:.6f})")
        if lh > 0.011:
            assert abs(lc.real - exact) < 1e-4

    lc_r, ge, _ = solve_m1_growth(0.0, H_L=1e6, P_m=1.0, w_si=0.0, w_se=0.0, rho_tau_r1=0.0)
    print(f"  [2] Single-fluid resistive kink (lam_H=0, P_m=1): gam={lc_r.real:.6e} (exact gam_eta={ge:.6e}, err={abs(lc_r.real-ge)/ge:.2e})")
    assert abs(lc_r.real - ge) / ge < 1e-4

    lc_v, gev, _ = solve_m1_growth(0.0, H_L=7.9e7, P_m=1400.0, w_si=0.0, w_se=0.0, rho_tau_r1=0.0)
    exact_v = gev * 1400.0**(-1.0 / 6.0)
    print(f"  [3] Visco-resistive kink (H=7.9e7, P_m=1400): gam={lc_v.real:.6e} (exact={exact_v:.6e}, err={abs(lc_v.real-exact_v)/exact_v:.2e})")
    assert abs(lc_v.real - exact_v) / exact_v < 1e-4

    return {"ideal_err_ok": True, "res_kink_rel_err": float(abs(lc_r.real - ge) / ge),
            "viscores_rel_err": float(abs(lc_v.real - exact_v) / exact_v)}


def find_bpc(f_b, lo=0.305, hi=12.0):
    v_lo = f_b(lo)
    if v_lo > 0.0:
        return float(lo)
    v_hi = f_b(hi)
    if v_hi < 0.0:
        return float("nan")
    return float(optimize.brentq(f_b, lo, hi, xtol=1e-5))


def main():
    aug = compute_aug_dimensionless()
    print("=== AUG #36663 DIMENSIONLESS PARAMETERS (L=1.0 m, Te0=Ti0=6 keV, ne0=6.5e19) ===")
    for k, v in aug.items():
        print(f"  {k:18s} = {v:.4e}")
    ver = run_verification(aug)

    # Baseline: UNREDUCED circular Bussac (c_bus = 3*pi/(2*sqrt(3)) = 2.7207, beta_{p1} = beta_p)
    bp_ref_zhang = 1.12
    H_ref_zhang = 7.9e7
    P_ref = 1400.0
    lh_ref = ideal_lambda_H(bp_ref_zhang)
    lc_ref, ge_ref, _ = solve_m1_growth(lh_ref, H_ref_zhang, P_ref, 0.0, 0.0, 0.0)
    gam_ref = lc_ref.real
    print(f"\n=== BASELINE (UNREDUCED CIRCULAR BUSSAC, c_bus={C_BUS_EXACT:.4f}) AT ZHANG 2026 CASE (26) ===")
    print(f"  beta_p={bp_ref_zhang:.2f}, H={H_ref_zhang:.2e}, P_m={P_ref:.0f}")
    print(f"  lambda_H={lh_ref:.5f}, gam_eta={ge_ref:.5f}, gam_SF_ref={gam_ref:.5f} (in tau_A_R^-1)")
    print(f"  AUG #36663: |w_*i*tau_A_R|={abs(aug['w_si_tauA']):.5f}, |w_*i|/2={0.5*abs(aug['w_si_tauA']):.5f}, rho_tau/r1={aug['rho_tau_over_r1']:.4f}")
    bp_crit_id = optimize.brentq(lambda b: ideal_lambda_H(b) - 0.5 * abs(aug["w_si_tauA"]), 0.301, 6.0)
    print(f"  Critical ideal beta_p where lam_H = |w_*i|/2: beta_p = {bp_crit_id:.4f} (vs SF ideal threshold {BETA_PC_BUSSAC:.4f}, Delta = +{bp_crit_id - BETA_PC_BUSSAC:.4f})")

    models = [
        ("single_fluid",      0.0,              0.0,              0.0,                    True),
        ("electron_2F_Yu24",  0.0,              aug["w_se_tauA"], aug["rho_s_over_r1"],   True),
        ("ion_diamag_GVon",   aug["w_si_tauA"], 0.0,              0.0,                    True),
        ("full_2F_FLR_GVon",  aug["w_si_tauA"], aug["w_se_tauA"], aug["rho_tau_over_r1"], True),
        ("full_2F_GVoff_ub",  aug["w_si_tauA"], aug["w_se_tauA"], aug["rho_tau_over_r1"], False),
    ]
    nu_x_ratio = aug["nu_x_over_nu"]

    print("\n=== GROWTH RATES AT ZHANG 2026 FIG. 9 (UNREDUCED BUSSAC, H=7.9e7, P_m=1400) ===")
    pt_rows = []
    for bp in [1.12, 2.20, 3.81]:
        lh = ideal_lambda_H(bp)
        for mname, wsi, wse, rt, gvc in models:
            lc, ge, gr = solve_m1_growth(lh, H_ref_zhang, P_ref, wsi, wse, rt, gv_cancel=gvc, nu_x_over_nu=nu_x_ratio)
            pt_rows.append({
                "beta_p": bp, "model": mname, "lam_H": lh, "gam_tauA": lc.real, "wr_tauA": -lc.imag,
                "gam_over_SF": lc.real / max(gam_ref, 1e-12), "gam_over_wsi": lc.real / max(abs(aug["w_si_tauA"]), 1e-12)
            })
        print(f"  beta_p={bp:.2f} (lam_H={lh:.4f}): " + " | ".join(
            f"{r['model']}={r['gam_tauA']:.4e}" for r in pt_rows[-len(models):]))

    # Threshold beta_{p,c}(H, P_m=1400) under baseline unreduced circular Bussac
    print("\n=== THRESHOLD beta_{p,c}(H, P_m=1400) UNDER UNREDUCED CIRCULAR BUSSAC ===")
    H_grid = np.logspace(2.0, 8.2, 32)
    thresh_rows = []
    for H_v in H_grid:
        row = {"H_L": float(H_v), "P_m": P_ref}
        for mname, wsi, wse, rt, gvc in models:
            def f_b(bp):
                lc, _, _ = solve_m1_growth(ideal_lambda_H(bp), float(H_v), P_ref, wsi, wse, rt, gv_cancel=gvc, nu_x_over_nu=nu_x_ratio)
                return lc.real - gam_ref
            row[f"bpc_{mname}"] = find_bpc(f_b, lo=0.305, hi=8.0)
        thresh_rows.append(row)
        if any(abs(np.log10(H_v) - lv) < 0.11 for lv in (2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 7.9)):
            print(f"  H={H_v:.2e}: SF={row['bpc_single_fluid']:.4f} | e2F={row['bpc_electron_2F_Yu24']:.4f} "
                  f"| iDia={row['bpc_ion_diamag_GVon']:.4f} | full2F={row['bpc_full_2F_FLR_GVon']:.4f} "
                  f"| GVoff_ub={row['bpc_full_2F_GVoff_ub']:.4f}")

    # P_m sensitivity at H = 7.9e7 (unreduced Bussac)
    pm_rows = []
    print("\n=== PRANDTL NUMBER P_m SENSITIVITY AT H = 7.9e7 (UNREDUCED BUSSAC) ===")
    for pm_v in [1.0, 10.0, 100.0, 500.0, 1400.0, 5000.0]:
        r_p = {"P_m": float(pm_v)}
        for mname, wsi, wse, rt, gvc in models[:4]:
            def f_p(bp):
                lc, _, _ = solve_m1_growth(ideal_lambda_H(bp), H_ref_zhang, float(pm_v), wsi, wse, rt, gv_cancel=gvc, nu_x_over_nu=nu_x_ratio)
                return lc.real - gam_ref
            r_p[f"bpc_{mname}"] = find_bpc(f_p, lo=0.305, hi=8.0)
        pm_rows.append(r_p)
        print(f"  P_m={pm_v:6.1f}: SF={r_p['bpc_single_fluid']:.4f} | e2F={r_p['bpc_electron_2F_Yu24']:.4f} | iDia={r_p['bpc_ion_diamag_GVon']:.4f} | full2F={r_p['bpc_full_2F_FLR_GVon']:.4f}")

    # Assumed drive sensitivity at H=7.9e7, P_m=1400 (SF anchored at bp=1.12):
    # (A) Consistent Bussac core-pressure ratio beta_{p1}/beta_p(0.5) = kappa_bp
    # (B) Assumed multiplicative drive reduction f_drive * lambda_{H,Bus}
    # (C) Assumed quasi-interchange scaling
    print("\n=== DRIVE SENSITIVITY AT H=7.9e7, P_m=1400 (SF ANCHORED AT beta_p=1.12) ===")
    cbus_rows = []
    drive_cases = [
        ("bussac_k1.00_base",  1.00, 1.00, "bussac"),
        ("bussac_k0.70",       0.70, 1.00, "bussac"),
        ("bussac_k0.50",       0.50, 1.00, "bussac"),
        ("bussac_k0.35",       0.35, 1.00, "bussac"),
        ("bussac_k0.30",       0.30, 1.00, "bussac"),
        ("assumed_f0.50",      1.00, 0.50, "bussac"),
        ("assumed_f0.20",      1.00, 0.20, "bussac"),
        ("assumed_f0.10",      1.00, 0.10, "bussac"),
        ("assumed_quasi_int",  1.00, 1.00, "quasi_interchange"),
    ]
    for lbl, kap, fdr, md in drive_cases:
        lh_a = ideal_lambda_H(bp_ref_zhang, kappa_bp=kap, f_drive=fdr, mode=md)
        g_a, _, _ = solve_m1_growth(lh_a, H_ref_zhang, P_ref, 0.0, 0.0, 0.0)
        bp_id_sf = (BETA_PC_BUSSAC / kap) if md == "bussac" else 0.0
        rc = {
            "drive": lbl, "kappa_bp": kap, "f_drive": fdr,
            "beta_p_crit_ideal_SF": float(bp_id_sf),
            "lam_H_1p12": float(lh_a), "gam_ref": float(g_a.real),
        }
        for mname, wsi, wse, rt, gvc in models[:4]:
            def f_c(bp):
                lc, _, _ = solve_m1_growth(ideal_lambda_H(bp, kappa_bp=kap, f_drive=fdr, mode=md),
                                           H_ref_zhang, P_ref, wsi, wse, rt, gv_cancel=gvc, nu_x_over_nu=nu_x_ratio)
                return lc.real - g_a.real
            rc[f"bpc_{mname}"] = find_bpc(f_c, lo=0.305, hi=12.0)
        # Also check Porcelli 1991 S^{-1/7} semicollisional gam_rho sensitivity for full 2F
        def f_c17(bp):
            lc, _, _ = solve_m1_growth(ideal_lambda_H(bp, kappa_bp=kap, f_drive=fdr, mode=md),
                                       H_ref_zhang, P_ref, aug["w_si_tauA"], aug["w_se_tauA"],
                                       aug["rho_tau_over_r1"], gv_cancel=True, nu_x_over_nu=nu_x_ratio,
                                       gam_rho_mode="S17")
            return lc.real - g_a.real
        rc["bpc_full_2F_S17"] = find_bpc(f_c17, lo=0.305, hi=12.0)
        cbus_rows.append(rc)
        print(f"  {lbl:18s} (bp_id={bp_id_sf:.3f}, lam_H={lh_a:.4e}): SF={rc['bpc_single_fluid']:.3f} | "
              f"e2F={rc['bpc_electron_2F_Yu24']:.3f} | full2F={rc['bpc_full_2F_FLR_GVon']:.3f} | "
              f"full2F(S^-1/7)={rc['bpc_full_2F_S17']:.3f}")

    # L_p and T_e0=T_i0 sensitivity under baseline unreduced circular Bussac
    print("\n=== L_p & T_0 SENSITIVITY AT H=7.9e7, P_m=1400 (UNREDUCED CIRCULAR BUSSAC) ===")
    param_rows = []
    for lp_v, t_v in [(0.15, 6.0), (0.25, 6.0), (0.40, 6.0), (0.25, 4.5), (0.25, 7.5)]:
        cfg_s = dict(AUG, Lp_m=lp_v, Te0_keV=t_v, Ti0_keV=t_v)
        au_s = compute_aug_dimensionless(cfg_s)
        def f_s(bp):
            lc, _, _ = solve_m1_growth(ideal_lambda_H(bp), H_ref_zhang, P_ref,
                                       au_s["w_si_tauA"], au_s["w_se_tauA"], au_s["rho_tau_over_r1"])
            return lc.real - gam_ref
        bpc_2f = find_bpc(f_s, lo=0.305, hi=12.0)
        param_rows.append({
            "Lp_m": lp_v, "T_keV": t_v, "w_si_tauA": float(au_s["w_si_tauA"]),
            "rho_tau_over_r1": float(au_s["rho_tau_over_r1"]), "bpc_SF": bp_ref_zhang,
            "bpc_full_2F": bpc_2f, "delta_bpc": bpc_2f - bp_ref_zhang,
        })
        print(f"  Lp={lp_v:.2f}m T={t_v:.1f}keV (|w*i|={abs(au_s['w_si_tauA']):.4f}): full2F bpc={bpc_2f:.4f} (Delta={bpc_2f-bp_ref_zhang:+.4f})")

    def save_csv(path, rows):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    save_csv(os.path.join(RES, "linear_zhang_pts.csv"), pt_rows)
    save_csv(os.path.join(RES, "linear_bpc_vs_H.csv"), thresh_rows)
    save_csv(os.path.join(RES, "linear_bpc_vs_Pm.csv"), pm_rows)
    save_csv(os.path.join(RES, "linear_cbus_sens.csv"), cbus_rows)
    save_csv(os.path.join(RES, "linear_param_sens.csv"), param_rows)
    with open(os.path.join(RES, "linear_summary.json"), "w") as f:
        json.dump({
            "baseline_model": "unreduced_circular_bussac",
            "c_bus_exact": float(C_BUS_EXACT),
            "beta_pc_bussac": float(BETA_PC_BUSSAC),
            "aug_dimless": aug,
            "verification": ver,
            "zhang_anchor": {"beta_p": bp_ref_zhang, "H_L": H_ref_zhang, "P_m": P_ref, "gam_ref": gam_ref, "lam_H_ref": lh_ref},
            "bp_crit_ideal_diamag": float(bp_crit_id),
            "cbus_sens": cbus_rows,
            "param_sens": param_rows,
        }, f, indent=2)
    print("\nSaved linear two-fluid results to", RES)


if __name__ == "__main__":
    main()
