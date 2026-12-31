#!/usr/bin/env python3
"""Main reproducible analysis for PC-011257:
Two-sided per-source and population bounds on the comoving lepton-to-ion ratio
xi = (n'_{e-} + n'_{e+}) / n'_i in gamma-ray-bright blazar jets.

Runs on 1 CPU core in ~250 seconds. Produces compact CSV/JSON outputs and figures.
"""
import csv
import json
import math
import os
import time
import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import physics as ph

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
OUT_DIR = os.path.join(ROOT, "outputs")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


def load_kang():
    rows = []
    with open(os.path.join(DATA_DIR, "kang2014_lsp30.csv"), "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            d = {}
            for k, v in r.items():
                if k in ("j2000_name", "source_name", "data_flag"):
                    d[k] = v
                else:
                    d[k] = float(v)
            rows.append(d)
    return rows


def load_rodrigues():
    rows = []
    with open(os.path.join(DATA_DIR, "rodrigues2024_324_clean.csv"), "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            d = {}
            for k, v in r.items():
                if k in ("cgrabs_name", "association", "blazar_class"):
                    d[k] = v
                else:
                    d[k] = float(v)
            rows.append(d)
    return rows


def make_log_grid_pdf_bpl(gmin, gb, gmax, p1, p2, n_g=48):
    """Normalized probability weights on log-spaced Lorentz-factor grid for broken PL."""
    lg = np.linspace(math.log(gmin), math.log(gmax), n_g)
    g = np.exp(lg)
    # Trapezoidal weights in log g: dN = N(g) g d(ln g)
    c = gb ** (p2 - p1)
    ng = np.where(g <= gb, g ** (-p1), c * (g ** (-p2)))
    integrand = ng * g
    w = np.zeros_like(g)
    dln = np.diff(lg)
    w[:-1] += 0.5 * dln
    w[1:] += 0.5 * dln
    pdf = integrand * w
    pdf /= np.sum(pdf)
    return g, pdf


def make_log_grid_pdf_pl(gmin, gmax, alpha, n_g=48):
    """Normalized probability weights on log-spaced Lorentz-factor grid for single PL."""
    lg = np.linspace(math.log(gmin), math.log(gmax), n_g)
    g = np.exp(lg)
    integrand = g ** (1.0 - alpha)
    w = np.zeros_like(g)
    dln = np.diff(lg)
    w[:-1] += 0.5 * dln
    w[1:] += 0.5 * dln
    pdf = integrand * w
    pdf /= np.sum(pdf)
    return g, pdf


def is_feasible_window(xi_min, xi_max):
    """True iff there exists a finite xi/A in [xi_min, xi_max].
    Explicitly rejects xi_min == +inf (power-infeasible) even when xi_max == +inf!
    """
    return math.isfinite(xi_min) and (xi_min <= xi_max)


def solve_xi_min_power(P_p0, P_B, P_e, P_cap, ion_floor=1.0):
    """Solve P_B + P_e + P_p0 / (xi/A) <= P_cap for minimum (xi/A).
    Returns: (xi_min, status)
      status = 'bound' if xi_min > ion_floor
               'unconstrained' if P_B + P_e + P_p0 <= P_cap (pure e-p allowed)
               'infeasible' if P_B + P_e >= P_cap (even pure e+- exceeds cap!)
    """
    rem = P_cap - (P_B + P_e)
    if rem <= 0.0:
        return math.inf, "infeasible"
    val = P_p0 / rem
    if val <= ion_floor:
        return ion_floor, "unconstrained"
    return val, "bound"


def part1_benchmarks():
    print("\n=== PART 1: Literature Benchmarks & Convention Audit ===")
    res = {}
    # 1a. Sikora (2016) FSRQ average
    Pp0 = 2.5e46
    PB = (5.0 / 3.0) * 1.0e45
    Pr = 2.0e45
    Prl = 2.5e45
    Mdot_c2 = 3.16e46  # L_d=3.16e45, eps_d=0.1
    xi_sik, st = solve_xi_min_power(Pp0, PB, 0.0, Prl, ion_floor=1.0)
    res["sikora2016"] = {
        "Pp0": Pp0, "PB_kappa53": PB, "Pr": Pr, "Prl": Prl,
        "Pp": Prl - PB, "sigma": PB / (Prl - PB),
        "eta_j_eps01": (Prl + Pr) / Mdot_c2,
        "xi_exact": xi_sik, "n_pairs_over_np": (xi_sik - 1.0) / 2.0,
        "f_pos": (xi_sik - 1.0) / (2.0 * xi_sik),
        "note": "Matches Sikora (2016) Eqs. (1)-(5): xi~30, n_pairs/n_p~15, sigma~2, eta_j~0.13-0.14.",
    }
    print(f"  Sikora (2016): xi={xi_sik:.2f}, n_pairs/n_p={(xi_sik-1)/2:.2f}, sigma={PB/(Prl-PB):.2f}, eta_j={(Prl+Pr)/Mdot_c2:.3f}")

    # 1b. Liodakis+ (2022a, 2024) optical CP benchmark
    with open(os.path.join(DATA_DIR, "provenance.json")) as f:
        cp_data = json.load(f)["sources"]["liodakis_cp"]["sources"]
    cp_bench = {}
    # Test literature hadronic B and Rodrigues/Kang leptonic B
    test_cases = {
        "3C 279": [("hadronic_min_LP20", 43.0, 18.3, "Pi_c_3sig"), ("hadronic_typical", 100.0, 18.3, "Pi_c_2sig"), ("kang2014_lep", 0.48, 19.36, "Pi_c_3sig"), ("rod2024_lep", 0.698, None, "Pi_c_3sig")],
        "PKS 1510-089": [("hadronic_min_LP20", 9.0, 35.3, "Pi_c_2sig"), ("hadronic_typical", 30.0, 35.3, "Pi_c_2sig"), ("typical_lep", 1.0, 35.3, "Pi_c_2sig")],
        "S4 0954+65": [("L24_ref_10G", 10.0, 11.6, "Pi_c_3sig"), ("L24_low_delta_6.1", 10.0, 6.1, "Pi_c_3sig"), ("rod2024_lep", 0.692, None, "Pi_c_3sig")],
    }
    # Fill Rodrigues Gamma for 3C 279 & S4 0954+65
    rod = {r["association"]: r for r in load_rodrigues()}
    cp_rows = []
    for sname, cases in test_cases.items():
        cd = cp_data[sname]
        for label, B, Gam, lim_key in cases:
            if Gam is None:
                Gam = rod[sname]["Gamma"]
            pic = cd[lim_key]
            xi_lio = ph.cp_xi_over_Z_min_liodakis(B, Gam, cd["nu_obs_Hz"], cd["Pi_l"], pic)
            xi_lw = ph.cp_xi_over_Z_min_legg_westfold(B, Gam, cd["nu_obs_Hz"], cd["Pi_l"], pic, cot_theta_p=1.0)
            f_lio = max(0.0, (xi_lio - 1.0) / (2.0 * xi_lio))
            f_lw = max(0.0, (xi_lw - 1.0) / (2.0 * xi_lw))
            cp_rows.append({
                "source": sname, "case": label, "B_G": B, "Gamma": Gam,
                "limit": lim_key, "Pi_c_max": pic,
                "xi_over_Z_min_liodakis": xi_lio, "f_pos_min_liodakis": f_lio,
                "xi_over_Z_min_LW_cot1": xi_lw, "f_pos_min_LW_cot1": f_lw,
            })
            print(f"  CP {sname:12s} [{label:18s}] B={B:5.2f} G, G={Gam:5.2f}: Liodakis xi/Z>={xi_lio:5.2f} (f>={f_lio:.3f}) | LW(cot=1) xi/Z>={xi_lw:5.2f}")
    res["cp_bounds"] = cp_rows

    # Save CP CSV
    with open(os.path.join(OUT_DIR, "optical_cp_bounds.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(cp_rows[0].keys()))
        w.writeheader()
        w.writerows(cp_rows)

    # 1c. Exact Compton-rocket Thomson vs GT10 Eq. (3)-(4) factor-of-2 proof (2 = 3 * 2/3)
    mu_iso, w_iso = np.polynomial.legendre.leggauss(48)
    w_iso = 0.5 * w_iso
    G = 15.0
    g = 100.0
    U0 = 2.65e-2
    fz, de = ph.comoving_kn_rates_single_gamma(g, G, 1e-4, U0, mu_iso, w_iso, n_mue=32, n_phi=32, thomson_only=True)
    bb = math.sqrt(1.0 - 1.0 / G**2)
    be = math.sqrt(1.0 - 1.0 / g**2)
    dE_4f = -de + ph.C_LIGHT * bb * fz
    mue_j, wm_j = np.polynomial.legendre.leggauss(64)
    wm_j = 0.5 * wm_j
    glab = G * g * (1.0 + bb * be * mue_j)
    blab2 = 1.0 - 1.0 / (glab * glab)
    jac = 1.0 + bb * be * mue_j
    dE_rl_jac = float(np.sum(wm_j * jac * (-(4.0 / 3.0) * ph.SIGMA_T * ph.C_LIGHT * U0 * glab**2 * blab2)))
    dE_rl_nojac = float(np.sum(wm_j * (-(4.0 / 3.0) * ph.SIGMA_T * ph.C_LIGHT * U0 * glab**2 * blab2)))
    t_dec_exact_factor = (ph.M_P_C2_ERG * G) / (bb * ph.C_LIGHT * abs(fz))
    t_cool_exact = (ph.M_P_C2_ERG * G) / abs(dE_4f)
    t_cool_gt10 = (9.0 / 16.0) * ph.M_P_C2_ERG / (ph.SIGMA_T * ph.C_LIGHT * U0 * g**2 * G)
    res["gt10_factor_check"] = {
        "Gamma": G, "gamma_e": g, "U_ext": U0,
        "dE_lab_4force_erg_s": dE_4f, "dE_lab_RL79_jac_erg_s": dE_rl_jac,
        "rl79_jac_rel_err": abs(dE_4f - dE_rl_jac) / abs(dE_rl_jac),
        "nojac_over_exact": dE_rl_nojac / dE_rl_jac,
        "t_dec_exact_s": t_dec_exact_factor, "t_cool_exact_s": t_cool_exact,
        "t_cool_gt10_s": t_cool_gt10,
        "t_dec_over_t_cool_exact": t_dec_exact_factor / t_cool_exact,
        "t_cool_gt10_over_t_cool_exact": t_cool_gt10 / t_cool_exact,
        "ratio_exact_to_gt10": t_dec_exact_factor / t_cool_gt10,
        "analytic_limit": 2.0,
    }
    print(f"  RL79 w/ jac (G=15, g=100): dE_lab/dt_lab={dE_4f:.10e}, rel_err={abs(dE_4f-dE_rl_jac)/abs(dE_rl_jac):.2e}, nojac/exact={dE_rl_nojac/dE_rl_jac:.5f}")
    print(f"  GT10 Eq.(4) check: t_dec/t_cool_ex={t_dec_exact_factor/t_cool_exact:.4f} (->3), t_cool_GT10/t_cool_ex={t_cool_gt10/t_cool_exact:.4f} (->3/2), t_dec/t_cool_GT10={t_dec_exact_factor/t_cool_gt10:.5f} (->2 = 3*2/3)")
    return res


def part2_kn_compton_rocket_study():
    print("\n=== PART 2: Full KN + Flattened-BLR Compton-Rocket Convergence & Ablation ===")
    # Representative FSRQ electron spectrum (Kang 2014 median-like)
    gmin, gb, gmax, p1, p2 = 50.0, 500.0, 5.0e4, 2.2, 4.0
    _, g_mean, g2_mean = ph.broken_pl_moments(gmin, gb, gmax, p1, p2)
    G = 15.0
    U0 = 2.65e-2   # canonical BLR energy density (erg/cm^3)
    eps_blr = 10.2 # Ly-alpha eV
    eps_ir = 0.3   # dusty torus ~1000 K eV
    t_var = 86400.0 # 1 day observer frame
    z = 1.0
    t_dyn = G * G * t_var / (1.0 + z)  # delta = Gamma => t_dyn = Gamma^2 t_var / (1+z)

    # 2a. Quadrature convergence table (one refinement beyond production (32,32,32), n_g=48)
    conv_rows = []
    mu_ref, w_ref, ur_ref = ph.blr_angle_distribution(64, r_ratio=0.5, theta_blr_deg=60.0)
    g_ref, pdf_ref = make_log_grid_pdf_bpl(gmin, gb, gmax, p1, p2, n_g=96)
    fz_ref, de_ref = ph.comoving_kn_rates_distribution(g_ref, pdf_ref, G, eps_blr, U0 * ur_ref, mu_ref, w_ref, n_mue=64, n_phi=64)
    for (nq, ng) in [(16, 24), (24, 32), (32, 48), (48, 64), (64, 96)]:
        mu_l, w_l, ur = ph.blr_angle_distribution(nq, r_ratio=0.5, theta_blr_deg=60.0)
        gg, pp = make_log_grid_pdf_bpl(gmin, gb, gmax, p1, p2, n_g=ng)
        fz, de = ph.comoving_kn_rates_distribution(gg, pp, G, eps_blr, U0 * ur, mu_l, w_l, n_mue=nq, n_phi=nq)
        xi_max = ph.cr_xi_over_A_max(fz, g_mean, G, t_dyn, delta_frac=0.5)
        conv_rows.append({
            "n_quad": nq, "n_g": ng, "Fz_dyn": fz, "dE_dt_erg_s": de,
            "rel_err_Fz": abs(fz - fz_ref) / abs(fz_ref),
            "rel_err_dE": abs(de - de_ref) / abs(de_ref),
            "xi_over_A_max": xi_max,
        })
        print(f"  Quad conv n={nq:2d}, ng={ng:2d}: Fz={fz:.6e}, rel_err={abs(fz-fz_ref)/abs(fz_ref):.2e}, xi/A_max={xi_max:.3f}")

    with open(os.path.join(OUT_DIR, "kn_quadrature_convergence.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conv_rows[0].keys()))
        w.writeheader()
        w.writerows(conv_rows)

    # 2b. Ablation grid: r_ratio = R_diss/R_BLR vs theta_BLR (Thomson vs KN)
    g_prod, pdf_prod = make_log_grid_pdf_bpl(gmin, gb, gmax, p1, p2, n_g=48)
    abl_rows = []
    r_grid = [0.0, 0.2, 0.5, 0.8, 1.05, 1.5, 2.0, 3.0, 5.0]
    tb_grid = [15.0, 30.0, 45.0, 60.0, 90.0]
    for tb in tb_grid:
        for rr in r_grid:
            mu_l, w_l, ur = ph.blr_angle_distribution(32, r_ratio=rr, theta_blr_deg=tb)
            fz_th, _ = ph.comoving_kn_rates_distribution(g_prod, pdf_prod, G, eps_blr, U0 * ur, mu_l, w_l, n_mue=24, n_phi=24, thomson_only=True)
            fz_kn, _ = ph.comoving_kn_rates_distribution(g_prod, pdf_prod, G, eps_blr, U0 * ur, mu_l, w_l, n_mue=24, n_phi=24, thomson_only=False)
            xi_th = ph.cr_xi_over_A_max(fz_th, g_mean, G, t_dyn, delta_frac=0.5)
            xi_kn = ph.cr_xi_over_A_max(fz_kn, g_mean, G, t_dyn, delta_frac=0.5)
            # Also IR torus baseline (U_IR = 0.025 * U0 ~ 6.6e-4 erg/cm^3, isotropic inside R_torus)
            abl_rows.append({
                "theta_BLR_deg": tb, "r_over_R_BLR": rr, "u_ratio": ur,
                "mean_mu_lab": float(np.sum(mu_l * w_l)),
                "Fz_thomson_dyn": fz_th, "Fz_kn_dyn": fz_kn,
                "kn_suppression_ratio": (fz_kn / fz_th) if fz_th != 0 else math.nan,
                "xi_over_A_max_thomson": xi_th, "xi_over_A_max_kn": xi_kn,
            })

    with open(os.path.join(OUT_DIR, "kn_blr_geometry_ablation.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(abl_rows[0].keys()))
        w.writeheader()
        w.writerows(abl_rows)

    # Also print IR torus comparison & gamma_min sweep for BLR isotropic (r=0, theta=90)
    mu_iso, w_iso, _ = ph.blr_angle_distribution(32, r_ratio=0.0, theta_blr_deg=90.0)
    print("  --- gamma_min sweep (BLR Ly-alpha 10.2 eV, U=0.0265, G=15, t_var=1d, z=1) ---")
    gm_rows = []
    for gm in [5.0, 10.0, 30.0, 50.0, 100.0, 300.0]:
        _, gm1, gm2 = ph.broken_pl_moments(gm, max(500.0, gm * 2.0), 5.0e4, 2.2, 4.0)
        gg, pp = make_log_grid_pdf_bpl(gm, max(500.0, gm * 2.0), 5.0e4, 2.2, 4.0, n_g=48)
        fz_th, _ = ph.comoving_kn_rates_distribution(gg, pp, G, eps_blr, U0, mu_iso, w_iso, 24, 24, thomson_only=True)
        fz_kn, _ = ph.comoving_kn_rates_distribution(gg, pp, G, eps_blr, U0, mu_iso, w_iso, 24, 24, thomson_only=False)
        # IR torus (covering 0.5, R_torus = 2.5e18 L_d,45^0.5 => U_IR = 0.5*L_d/(4pi c R_torus^2) = 2.12e-4 erg/cm^3!)
        U_ir = 2.12e-4
        fz_ir, _ = ph.comoving_kn_rates_distribution(gg, pp, G, eps_ir, U_ir, mu_iso, w_iso, 24, 24, thomson_only=False)
        xi_th = ph.cr_xi_over_A_max(fz_th, gm1, G, t_dyn, delta_frac=0.5)
        xi_kn = ph.cr_xi_over_A_max(fz_kn, gm1, G, t_dyn, delta_frac=0.5)
        xi_ir = ph.cr_xi_over_A_max(fz_ir, gm1, G, t_dyn, delta_frac=0.5)
        gm_rows.append({
            "gamma_min": gm, "g_mean": gm1, "g2_mean": gm2,
            "kn_over_th_BLR": fz_kn / fz_th,
            "xiA_max_BLR_Th": xi_th, "xiA_max_BLR_KN": xi_kn, "xiA_max_IR_KN": xi_ir,
        })
        print(f"    gmin={gm:5.1f} (<g>={gm1:5.1f}, <g^2>={gm2:7.0f}): KN/Th={fz_kn/fz_th:.3f} | xi/A_max: BLR_Th={xi_th:6.2f}, BLR_KN={xi_kn:6.2f}, IR_KN={xi_ir:7.1f}")
    with open(os.path.join(OUT_DIR, "kn_gmin_sweep.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(gm_rows[0].keys()))
        w.writeheader()
        w.writerows(gm_rows)

    # Key summary printouts for r=0.5 across theta_BLR
    print("  --- BLR flattening at r/R_BLR=0.5 (G=15, gmin=50, gb=500, p1=2.2, p2=4.0) ---")
    for row in abl_rows:
        if row["r_over_R_BLR"] == 0.5:
            print(f"    theta={row['theta_BLR_deg']:4.0f} deg: u_rat={row['u_ratio']:.3f}, <mu>={row['mean_mu_lab']:+.3f}, KN/Th={row['kn_suppression_ratio']:.3f}, xi/A_max(Th)={row['xi_over_A_max_thomson']:.2f}, xi/A_max(KN)={row['xi_over_A_max_kn']:.2f}")
    return abl_rows, gm_rows


def part3_kang2014_analysis():
    print("\n=== PART 3: Kang, Chen & Wu (2014) 30 LSP Blazars — Per-Source & MC Bounds ===")
    rows = load_kang()
    # Cross-check L151 & published P_jet^151 (using flat LCDM H0=67.4 vs Kang's cosmology)
    L151_arr = np.array([ph.L151_W_Hz_sr(r["F151_Jy"], r["z"], alpha_r=0.8) for r in rows])
    Q_gs13_check = np.array([ph.Q_lobe_gs13(L) for L in L151_arr])
    log_diff = np.log10(Q_gs13_check) - np.array([r["log10_Pjet151"] for r in rows])
    print(f"  Cosmology/Eq.(7) [GS13 ref 52] cross-check vs Kang Table 2 logP151: median diff={np.median(log_diff):+.3f} dex, max|diff|={np.max(np.abs(log_diff)):.3f} dex")
    L151_med = float(np.median(L151_arr))

    # R1 Audit: Kang (2014) Table 2 missing 1/(1+z) in R = c * delta * t_var!
    dlogPB_noz, dlogPB_z, dlogPp_noz, dlogPe_noz = [], [], [], []
    tvar_outliers = []
    n_tvar_missing = sum(1 for r in rows if math.isnan(r["t_var_day"]))
    for r in rows:
        z, d, B, tv = r["z"], r["delta"], r["B_G"], r["t_var_used_day"]
        R_noz = ph.C_LIGHT * d * (tv * 86400.0)
        R_z = R_noz / (1.0 + z)
        pb_noz = math.log10(math.pi * R_noz**2 * d**2 * ph.C_LIGHT * B**2 / (8.0 * math.pi))
        pb_z = math.log10(math.pi * R_z**2 * d**2 * ph.C_LIGHT * B**2 / (8.0 * math.pi))
        gb = r["gamma_b"]
        I0, gm1, _ = ph.broken_pl_moments(r["gamma_min"], gb, 100.0 * gb, r["p1"], r["p2"])
        # Note N0_cm3 in Table 1 is normalization N0 at gamma<=gamma_b (per cm^3 per dgamma)
        pe_noz = math.log10(math.pi * R_noz**2 * d**2 * ph.C_LIGHT * r["N0_cm3"] * I0 * gm1 * ph.M_E_C2_ERG)
        pp_noz = math.log10(math.pi * R_noz**2 * d**2 * ph.C_LIGHT * r["N0_cm3"] * I0 * ph.M_P_C2_ERG)
        dlogPB_noz.append(r["log10_PB_1s"] - pb_noz)
        dlogPB_z.append(r["log10_PB_1s"] - pb_z)
        dlogPe_noz.append(r["log10_Pe_1s"] - pe_noz)
        dlogPp_noz.append(r["log10_Pp_1s"] - pp_noz)
        if abs(r["log10_PB_1s"] - pb_noz) > 0.05:
            R_imp = math.sqrt((10.0 ** r["log10_PB_1s"]) / (math.pi * d**2 * ph.C_LIGHT * B**2 / (8.0 * math.pi)))
            tv_imp = R_imp / (ph.C_LIGHT * d * 86400.0)
            tvar_outliers.append({"source": r["source_name"], "t_var_table_d": tv, "t_var_implied_d": round(tv_imp, 3), "dlogPB_noz": round(r["log10_PB_1s"] - pb_noz, 4)})
    a_pb = np.array(dlogPB_noz)
    m28 = np.abs(a_pb) < 0.05
    opz2 = np.array([(1.0 + r["z"]) ** 2 for r in rows])

    # First-principles P_r radiative audit: test directly whether Kang's SED fit used R_noz or R_z!
    # P_r = pi R^2 Gamma^2 c U'_r = (1/4) Gamma^2 L'_rad (synchrotron + SSC + IR torus U_IR = 2.12e-4 erg/cm^3).
    U_ir_audit = 2.12e-4
    dPr_noz, dPr_z, ssc_fracs, pr_caseB_ratios = [], [], [], []
    for idx_r, r in enumerate(rows):
        z, d, B = r["z"], r["delta"], r["B_G"]
        tv_eff = 0.43 if idx_r in (5, 6) else r["t_var_used_day"]
        gb = r["gamma_b"]
        I0_a, _, g2m_a = ph.broken_pl_moments(r["gamma_min"], gb, 100.0 * gb, r["p1"], r["p2"])
        ne_a = r["N0_cm3"] * I0_a
        R_n = ph.C_LIGHT * d * (tv_eff * 86400.0)
        Up_B_a = B * B / (8.0 * math.pi)
        Up_ir_a = (4.0 / 3.0) * (d * d) * U_ir_audit
        Lp_syn_n = (4.0 / 3.0) * ph.SIGMA_T * ph.C_LIGHT * Up_B_a * ((4.0 / 3.0) * math.pi * R_n**3) * ne_a * g2m_a
        Up_syn_n = (3.0 / 4.0) * Lp_syn_n / (4.0 * math.pi * R_n**2 * ph.C_LIGHT)
        Lp_tot_n = Lp_syn_n * (1.0 + (Up_syn_n + Up_ir_a) / Up_B_a)
        pr_n = math.log10(0.25 * d * d * Lp_tot_n)
        Lp_syn_z = Lp_syn_n / ((1.0 + z) ** 3)
        Up_syn_z = Up_syn_n / (1.0 + z)
        pr_z = math.log10(0.25 * d * d * Lp_syn_z * (1.0 + (Up_syn_z + Up_ir_a) / Up_B_a))
        dPr_noz.append(r["log10_Pr_1s"] - pr_n)
        dPr_z.append(r["log10_Pr_1s"] - pr_z)
        ssc_fracs.append(Up_syn_n / (Up_B_a + Up_syn_n + Up_ir_a))
        pr_caseB_ratios.append((Up_B_a + ((1.0 + z) ** 2) * Up_syn_n + Up_ir_a) / (Up_B_a + Up_syn_n + Up_ir_a))
    lz_a = np.array([math.log10(1.0 + r["z"]) for r in rows])
    dPr_noz_a, dPr_z_a = np.array(dPr_noz), np.array(dPr_z)
    pr_audit = {
        "U_ir_erg_cm3": U_ir_audit,
        "R_noz_all30_med_dex": float(np.median(dPr_noz_a)),
        "R_noz_all30_std_dex": float(np.std(dPr_noz_a)),
        "R_noz_28_slope_vs_log1pz": float(np.polyfit(lz_a[m28], dPr_noz_a[m28], 1)[0]),
        "R_z_28_med_dex": float(np.median(dPr_z_a[m28])),
        "R_z_28_std_dex": float(np.std(dPr_z_a[m28])),
        "R_z_28_slope_vs_log1pz": float(np.polyfit(lz_a[m28], dPr_z_a[m28], 1)[0]),
        "R_z_28_corr_with_log1pz": float(np.corrcoef(lz_a[m28], dPr_z_a[m28])[0, 1]),
        "ssc_fraction_med": float(np.median(ssc_fracs)),
        "ssc_fraction_p84": float(np.percentile(ssc_fracs, 84)),
        "ssc_fraction_max": float(np.max(ssc_fracs)),
        "caseB_Pr_ratio_med": float(np.median(pr_caseB_ratios)),
        "caseB_Pr_ratio_p84": float(np.percentile(pr_caseB_ratios, 84)),
        "caseB_Pr_ratio_max": float(np.max(pr_caseB_ratios)),
        "per_source_log1pz": [float(x) for x in lz_a],
        "per_source_dPr_noz": [float(x) for x in dPr_noz_a],
        "per_source_dPr_z": [float(x) for x in dPr_z_a],
        "per_source_is_normal28": [bool(x) for x in m28],
    }

    kang_audit = {
        "n_matching_R_no_1pz": int(m28.sum()),
        "max_abs_dlogPB_28": float(np.max(np.abs(a_pb[m28]))),
        "med_abs_dlogPB_28": float(np.median(np.abs(a_pb[m28]))),
        "max_abs_dlogPe_28": float(np.max(np.abs(np.array(dlogPe_noz)[m28]))),
        "max_abs_dlogPp_28": float(np.max(np.abs(np.array(dlogPp_noz)[m28]))),
        "one_plus_z_sq_min": float(opz2.min()), "one_plus_z_sq_med": float(np.median(opz2)), "one_plus_z_sq_max": float(opz2.max()),
        "n_tvar_missing_default_1d": n_tvar_missing,
        "tvar_outliers": tvar_outliers,
        "pr_radiative_audit": pr_audit,
    }
    print(f"  [R1 AUDIT] Kang Table 2 matches R=c*d*t_var (no 1/(1+z)): {kang_audit['n_matching_R_no_1pz']}/30 rows (max|dlogPB|={kang_audit['max_abs_dlogPB_28']:.4f}, dlogPe={kang_audit['max_abs_dlogPe_28']:.4f}, dlogPp={kang_audit['max_abs_dlogPp_28']:.4f} dex)")
    print(f"  [R1 AUDIT] (1+z)^2 inflation: {kang_audit['one_plus_z_sq_min']:.2f}--{kang_audit['one_plus_z_sq_max']:.2f}x (med {kang_audit['one_plus_z_sq_med']:.2f}x); {n_tvar_missing}/30 lack measured t_var; outliers={tvar_outliers}")
    print(f"  [Pr AUDIT] 0.25*G^2*L'(U_IR=2.12e-4): R_noz(all 30) med={pr_audit['R_noz_all30_med_dex']:+.3f} std={pr_audit['R_noz_all30_std_dex']:.3f} dex (slope={pr_audit['R_noz_28_slope_vs_log1pz']:+.2f}) vs R_z(28) slope={pr_audit['R_z_28_slope_vs_log1pz']:+.2f} (r={pr_audit['R_z_28_corr_with_log1pz']:+.3f}, std={pr_audit['R_z_28_std_dex']:.3f} dex); SSC frac med={pr_audit['ssc_fraction_med']:.3f}")

    # Deterministic scenario table per source (ALL TWO-SIDED!)
    # Primary results lead with (1+z)^2-corrected Case A & Case B; published Table 2 kept as comparison.
    mu_blr_05, w_blr_05, ur_05 = ph.blr_angle_distribution(24, r_ratio=0.5, theta_blr_deg=90.0)
    mu_iso, w_iso, _ = ph.blr_angle_distribution(24, r_ratio=0.0, theta_blr_deg=90.0)
    per_src = []
    outlier_recomp_inf = {"GS13": 0, "W10": 0, "InIC": 0}
    for i, r in enumerate(rows):
        L151 = float(L151_arr[i])
        PB_1s = 10 ** r["log10_PB_1s"]
        Pe_1s = 10 ** r["log10_Pe_1s"]
        Pp0_1s = 10 ** r["log10_Pp_1s"]
        Pr_1s = 10 ** r["log10_Pr_1s"]
        # TWO-SIDED published powers (comparison only):
        PB_k1 = 2.0 * PB_1s
        PB_k43 = 2.0 * (4.0 / 3.0) * PB_1s
        PB_k53 = 2.0 * (5.0 / 3.0) * PB_1s
        Pe = 2.0 * Pe_1s
        Pp0 = 2.0 * Pp0_1s
        Pr = 2.0 * Pr_1s

        # Lobe power calibrations (two-sided erg/s)
        Q_gs13 = 10 ** r["log10_Pjet151"]  # Kang Table 2 published Eq. 7 (ref [52] = Godfrey & Shabala 2013)
        Q_w10 = ph.Q_lobe_willott1999(L151, f_W=10.0)
        Q_w20 = ph.Q_lobe_willott1999(L151, f_W=20.0)
        Q_in_ic = ph.Q_lobe_ineson2017_ic(L151)
        Q_in_eq = ph.Q_lobe_ineson2017_eq(L151)
        Q_gs16 = ph.Q_lobe_gs16_debiased(L151, L151_med, ph.Q_lobe_ineson2017_ic(L151_med), beta_L=0.3)

        # (1+z)^2 correction assumptions (PRIMARY):
        # Case A (Table 2 bug only): divide PB, Pe, Pp0 by (1+z)^2.
        # Case B (SED fit also used R = c*delta*t_var; preserve N_tot ~ R^3 N_0 at fixed B, delta):
        #   divide PB by (1+z)^2, multiply Pe and Pp0 by (1+z).
        opz = 1.0 + r["z"]
        opz2 = opz * opz
        s_gs13_A, st_gs13_A = solve_xi_min_power(Pp0 / opz2, PB_k1 / opz2, Pe / opz2, Q_gs13)
        s_w10_A, st_w10_A = solve_xi_min_power(Pp0 / opz2, PB_k53 / opz2, Pe / opz2, Q_w10)
        s_in_A, st_in_A = solve_xi_min_power(Pp0 / opz2, PB_k53 / opz2, Pe / opz2, Q_in_ic)
        s_ineq_A, st_ineq_A = solve_xi_min_power(Pp0 / opz2, PB_k53 / opz2, Pe / opz2, Q_in_eq)
        s_gs16_A, st_gs16_A = solve_xi_min_power(Pp0 / opz2, PB_k53 / opz2, Pe / opz2, Q_gs16)
        s_cons_A, st_cons_A = solve_xi_min_power(Pp0 / opz2, PB_k43 / opz2, Pe / opz2, Q_w20 / 0.1)

        s_gs13_B, st_gs13_B = solve_xi_min_power(Pp0 * opz, PB_k1 / opz2, Pe * opz, Q_gs13)
        s_w10_B, st_w10_B = solve_xi_min_power(Pp0 * opz, PB_k53 / opz2, Pe * opz, Q_w10)
        s_in_B, st_in_B = solve_xi_min_power(Pp0 * opz, PB_k53 / opz2, Pe * opz, Q_in_ic)
        s_ineq_B, st_ineq_B = solve_xi_min_power(Pp0 * opz, PB_k53 / opz2, Pe * opz, Q_in_eq)
        s_gs16_B, st_gs16_B = solve_xi_min_power(Pp0 * opz, PB_k53 / opz2, Pe * opz, Q_gs16)
        s_cons_B, st_cons_B = solve_xi_min_power(Pp0 * opz, PB_k43 / opz2, Pe * opz, Q_w20 / 0.1)

        # Outlier sensitivity check: recompute strictly from Table 1 t_var & R=c*delta*t_var/(1+z)
        gb = r["gamma_b"]
        gmax = 100.0 * gb
        I0_k, g_mean, g2_mean = ph.broken_pl_moments(r["gamma_min"], gb, gmax, r["p1"], r["p2"])
        R_z_t1 = ph.C_LIGHT * r["delta"] * (r["t_var_used_day"] * 86400.0) / opz
        pb1_t1 = 2.0 * math.pi * R_z_t1**2 * (r["delta"] ** 2) * ph.C_LIGHT * (r["B_G"] ** 2) / (8.0 * math.pi)
        pe_t1 = 2.0 * math.pi * R_z_t1**2 * (r["delta"] ** 2) * ph.C_LIGHT * r["N0_cm3"] * I0_k * g_mean * ph.M_E_C2_ERG
        pp_t1 = 2.0 * math.pi * R_z_t1**2 * (r["delta"] ** 2) * ph.C_LIGHT * r["N0_cm3"] * I0_k * ph.M_P_C2_ERG
        if solve_xi_min_power(pp_t1, pb1_t1, pe_t1, Q_gs13)[1] == "infeasible":
            outlier_recomp_inf["GS13"] += 1
        if solve_xi_min_power(pp_t1, (5.0 / 3.0) * pb1_t1, pe_t1, Q_w10)[1] == "infeasible":
            outlier_recomp_inf["W10"] += 1
        if solve_xi_min_power(pp_t1, (5.0 / 3.0) * pb1_t1, pe_t1, Q_in_ic)[1] == "infeasible":
            outlier_recomp_inf["InIC"] += 1

        # Published Table 2 powers (comparison only)
        s1_gs13_2s, st1 = solve_xi_min_power(Pp0, PB_k1, Pe, Q_gs13)
        s2_w10, st2 = solve_xi_min_power(Pp0, PB_k53, Pe, Q_w10)
        s3_in_ic, st3 = solve_xi_min_power(Pp0, PB_k53, Pe, Q_in_ic)
        s4_in_eq, st4 = solve_xi_min_power(Pp0, PB_k53, Pe, Q_in_eq)
        s5_gs16, st5 = solve_xi_min_power(Pp0, PB_k53, Pe, Q_gs16)
        s7_cons, st7 = solve_xi_min_power(Pp0, PB_k43, Pe, Q_w20 / 0.1)
        s0_kang_1s, _ = solve_xi_min_power(Pp0_1s, PB_1s, Pe_1s, Q_gs13)

        # Max feasible duty cycles (Ineson IC): Case A, Case B, Published
        f_duty_max_ep_A = Q_in_ic / ((PB_k53 + Pe + Pp0) / opz2)
        f_duty_max_pair_A = Q_in_ic / ((PB_k53 + Pe) / opz2)
        f_duty_max_ep_B = Q_in_ic / (PB_k53 / opz2 + (Pe + Pp0) * opz)
        f_duty_max_pair_B = Q_in_ic / (PB_k53 / opz2 + Pe * opz)
        f_duty_max_ep_pub = Q_in_ic / (PB_k53 + Pe + Pp0)
        f_duty_max_pair_pub = Q_in_ic / (PB_k53 + Pe)

        # Upper bounds: Tavecchio+2025 Eq. (7) (using delta_nth, NOT Doppler!) + KN Compton-rocket
        xi_tav_e1 = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=1.0, eps_e=1.0, Gamma_u=2.0)
        xi_tav_e01_pure = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=1.0, eps_e=0.1, Gamma_u=2.0)
        xi_tav_e01_hyb = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=0.1, eps_e=0.1, Gamma_u=2.0)
        xi_tav_e1_Gu3 = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=1.0, eps_e=1.0, Gamma_u=3.0)

        gg, pp = make_log_grid_pdf_bpl(r["gamma_min"], gb, gmax, r["p1"], r["p2"], n_g=32)
        t_dyn = (r["delta"] ** 2) * (r["t_var_used_day"] * 86400.0) / opz
        fz_blr, _ = ph.comoving_kn_rates_distribution(gg, pp, r["delta"], 10.2, 2.65e-2 * ur_05, mu_blr_05, w_blr_05, 16, 16, thomson_only=False)
        fz_ir, _ = ph.comoving_kn_rates_distribution(gg, pp, r["delta"], 0.3, 2.12e-4, mu_iso, w_iso, 16, 16, thomson_only=False)
        xi_cr_blr = ph.cr_xi_over_A_max(fz_blr, g_mean, r["delta"], t_dyn, delta_frac=0.5)
        xi_cr_ir = ph.cr_xi_over_A_max(fz_ir, g_mean, r["delta"], t_dyn, delta_frac=0.5)

        per_src.append({
            "j2000_name": r["j2000_name"], "source_name": r["source_name"], "z": r["z"],
            "F151_Jy": r["F151_Jy"], "log10_L151": math.log10(L151),
            "gamma_min": r["gamma_min"], "g_mean": g_mean, "delta": r["delta"], "B_G": r["B_G"],
            "log10_Pjet_2s_caseA": math.log10((Pp0 + PB_k53 + Pe) / opz2),
            "log10_Pjet_2s_caseB": math.log10(PB_k53 / opz2 + (Pp0 + Pe) * opz),
            "log10_Pjet_2s_pub": math.log10(Pp0 + PB_k53 + Pe),
            "log10_Pr_2s": math.log10(Pr),
            "log10_Q_gs13": math.log10(Q_gs13), "log10_Q_w10": math.log10(Q_w10),
            "log10_Q_in_ic": math.log10(Q_in_ic), "log10_Q_in_eq": math.log10(Q_in_eq),
            # Primary (1+z)^2-corrected Case A & Case B bounds
            "xiA_min_gs13_caseA": s_gs13_A, "st_gs13_caseA": st_gs13_A,
            "xiA_min_w10_caseA": s_w10_A, "st_w10_caseA": st_w10_A,
            "xiA_min_in_ic_caseA": s_in_A, "st_in_ic_caseA": st_in_A,
            "xiA_min_in_eq_caseA": s_ineq_A, "st_in_eq_caseA": st_ineq_A,
            "xiA_min_gs16_caseA": s_gs16_A, "st_gs16_caseA": st_gs16_A,
            "xiA_min_cons_caseA": s_cons_A, "st_cons_caseA": st_cons_A,
            "xiA_min_gs13_caseB": s_gs13_B, "st_gs13_caseB": st_gs13_B,
            "xiA_min_w10_caseB": s_w10_B, "st_w10_caseB": st_w10_B,
            "xiA_min_in_ic_caseB": s_in_B, "st_in_ic_caseB": st_in_B,
            "xiA_min_in_eq_caseB": s_ineq_B, "st_in_eq_caseB": st_ineq_B,
            "xiA_min_gs16_caseB": s_gs16_B, "st_gs16_caseB": st_gs16_B,
            "xiA_min_cons_caseB": s_cons_B, "st_cons_caseB": st_cons_B,
            # Published Table 2 comparison
            "xi_kang_1s": s0_kang_1s,
            "xiA_min_gs13_2s": s1_gs13_2s, "st_gs13_2s": st1,
            "xiA_min_w10": s2_w10, "st_w10": st2,
            "xiA_min_in_ic": s3_in_ic, "st_in_ic": st3,
            "xiA_min_in_eq": s4_in_eq, "st_in_eq": st4,
            "xiA_min_gs16": s5_gs16, "st_gs16": st5,
            "xiA_min_cons_fd01_fw20": s7_cons,
            # Upper bounds
            "xiA_max_cr_blr_kn": xi_cr_blr,
            "xiA_max_cr_ir_kn": xi_cr_ir,
            "xiA_max_tav_e1": xi_tav_e1,
            "xiA_max_tav_e1_Gu3": xi_tav_e1_Gu3,
            "xiA_max_tav_e01_pure": xi_tav_e01_pure,
            "xiA_max_tav_e01_hyb": xi_tav_e01_hyb,
            # Max feasible duty cycles
            "f_duty_max_ep_in_ic_caseA": f_duty_max_ep_A,
            "f_duty_max_pair_in_ic_caseA": f_duty_max_pair_A,
            "f_duty_max_ep_in_ic_caseB": f_duty_max_ep_B,
            "f_duty_max_pair_in_ic_caseB": f_duty_max_pair_B,
            "f_duty_max_ep_in_ic": f_duty_max_ep_pub,
            "f_duty_max_pair_in_ic": f_duty_max_pair_pub,
        })

    out_csv = os.path.join(OUT_DIR, "kang2014_per_source_bounds.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_src[0].keys()))
        w.writeheader()
        w.writerows(per_src)

    # Print summary across scenarios (leading with Case A & Case B!)
    def summ_dict(col, st_col=None):
        vals = [x[col] for x in per_src if math.isfinite(x[col])]
        n_inf = sum(1 for x in per_src if math.isinf(x[col]))
        arr = np.array(vals)
        q16, q50, q84 = np.percentile(arr, [16, 50, 84]) if len(vals) else (math.nan, math.nan, math.nan)
        d = {"med": float(q50), "p16": float(q16), "p84": float(q84), "n_fin": len(vals), "n_inf": n_inf}
        if st_col is not None:
            d["n_bound"] = sum(1 for x in per_src if x[st_col] == "bound")
            d["n_uncon"] = sum(1 for x in per_src if x[st_col] == "unconstrained")
            d["n_infeas"] = sum(1 for x in per_src if x[st_col] == "infeasible")
        return d

    def summ(col):
        d = summ_dict(col)
        return f"med={d['med']:6.2f} (16-84%: {d['p16']:5.2f}--{d['p84']:6.2f}), n_fin={d['n_fin']}/30, n_inf={d['n_inf']}"

    print("  --- Deterministic two-sided xi/A bounds across Kang 2014 (PRIMARY: Case A & Case B corrected) ---")
    det_cols = [
        ("xiA_min_gs13_caseA", "st_gs13_caseA"), ("xiA_min_w10_caseA", "st_w10_caseA"),
        ("xiA_min_in_ic_caseA", "st_in_ic_caseA"), ("xiA_min_in_eq_caseA", "st_in_eq_caseA"),
        ("xiA_min_gs16_caseA", "st_gs16_caseA"), ("xiA_min_cons_caseA", "st_cons_caseA"),
        ("xiA_min_gs13_caseB", "st_gs13_caseB"), ("xiA_min_w10_caseB", "st_w10_caseB"),
        ("xiA_min_in_ic_caseB", "st_in_ic_caseB"), ("xiA_min_in_eq_caseB", "st_in_eq_caseB"),
        ("xiA_min_gs16_caseB", "st_gs16_caseB"), ("xiA_min_cons_caseB", "st_cons_caseB"),
        ("xi_kang_1s", None), ("xiA_min_gs13_2s", "st_gs13_2s"), ("xiA_min_w10", "st_w10"),
        ("xiA_min_in_ic", "st_in_ic"), ("xiA_min_in_eq", "st_in_eq"), ("xiA_min_gs16", "st_gs16"),
        ("xiA_min_cons_fd01_fw20", None),
        ("xiA_max_cr_blr_kn", None), ("xiA_max_cr_ir_kn", None),
        ("xiA_max_tav_e1", None), ("xiA_max_tav_e1_Gu3", None),
        ("xiA_max_tav_e01_pure", None), ("xiA_max_tav_e01_hyb", None),
        ("f_duty_max_ep_in_ic_caseA", None), ("f_duty_max_pair_in_ic_caseA", None),
        ("f_duty_max_ep_in_ic_caseB", None), ("f_duty_max_pair_in_ic_caseB", None),
        ("f_duty_max_ep_in_ic", None), ("f_duty_max_pair_in_ic", None),
    ]
    det_summary = {}
    for col, st_col in det_cols:
        det_summary[col] = summ_dict(col, st_col)
        print(f"    {col:28s}: {summ(col)}")

    kang_audit["case_sensitivity_infeasible"] = {
        "CaseA_div_1pz2": {"GS13": sum(1 for x in per_src if x["st_gs13_caseA"] == "infeasible"),
                           "W10": sum(1 for x in per_src if x["st_w10_caseA"] == "infeasible"),
                           "InIC": sum(1 for x in per_src if x["st_in_ic_caseA"] == "infeasible"),
                           "InEq": sum(1 for x in per_src if x["st_in_eq_caseA"] == "infeasible"),
                           "GS16": sum(1 for x in per_src if x["st_gs16_caseA"] == "infeasible")},
        "CaseB_PB_div_Pe_mul": {"GS13": sum(1 for x in per_src if x["st_gs13_caseB"] == "infeasible"),
                                "W10": sum(1 for x in per_src if x["st_w10_caseB"] == "infeasible"),
                                "InIC": sum(1 for x in per_src if x["st_in_ic_caseB"] == "infeasible"),
                                "InEq": sum(1 for x in per_src if x["st_in_eq_caseB"] == "infeasible"),
                                "GS16": sum(1 for x in per_src if x["st_gs16_caseB"] == "infeasible")},
        "Direct_Table1_Rz_all30": outlier_recomp_inf,
        "published_comparison": {"GS13": sum(1 for x in per_src if x["st_gs13_2s"] == "infeasible"),
                                 "W10": sum(1 for x in per_src if x["st_w10"] == "infeasible"),
                                 "InIC": sum(1 for x in per_src if x["st_in_ic"] == "infeasible"),
                                 "InEq": sum(1 for x in per_src if x["st_in_eq"] == "infeasible"),
                                 "GS16": sum(1 for x in per_src if x["st_gs16"] == "infeasible")},
    }
    raw_by_j = {r["j2000_name"]: r for r in rows}
    # Case C: exact Syn+SSC+EC-IR similarity-invariant refit at R = c*delta*t_var/(1+z)
    # (delta -> (1+z)^(1/4)*delta, B -> (1+z)^(1/4)*B, gamma' -> (1+z)^(-1/4)*gamma', N_tot -> N_tot/(1+z))
    # => PB -> PB*(1+z)^(-1/2), Pe -> Pe (invariant), Pp0 -> Pp0*(1+z)^(+1/4)
    caseC_vals = {cal: [] for cal in ("GS13", "W10", "InIC", "InEq", "GS16", "Cons")}
    caseC_ir_win = {"GS13": 0, "W10": 0, "InIC": 0}
    L151_med_c = float(np.median([10.0 ** x["log10_L151"] for x in per_src]))
    Q_anc_c = ph.Q_lobe_ineson2017_ic(L151_med_c)
    gmin_C_all = []
    for x in per_src:
        rk = raw_by_j[x["j2000_name"]]
        lam = 1.0 + x["z"]
        gmin_C_all.append(rk["gamma_min"] * (lam ** -0.25))
        PB_C1 = (2.0 * (10.0 ** rk["log10_PB_1s"])) * (lam ** -0.5)
        Pe_C = 2.0 * (10.0 ** rk["log10_Pe_1s"])
        Pp_C = (2.0 * (10.0 ** rk["log10_Pp_1s"])) * (lam ** 0.25)
        L151_i = 10.0 ** x["log10_L151"]
        Q_gs16_i = ph.Q_lobe_gs16_debiased(L151_i, L151_med_c, Q_anc_c, beta_L=0.3)
        Q_cons_i = ph.Q_lobe_willott1999(L151_i, f_W=20.0) / 0.1
        for ck, kB_c, Q_c in [
            ("GS13", 1.0, 10.0 ** x["log10_Q_gs13"]),
            ("W10", 5.0 / 3.0, 10.0 ** x["log10_Q_w10"]),
            ("InIC", 5.0 / 3.0, 10.0 ** x["log10_Q_in_ic"]),
            ("InEq", 5.0 / 3.0, 10.0 ** x["log10_Q_in_eq"]),
            ("GS16", 5.0 / 3.0, Q_gs16_i),
            ("Cons", 4.0 / 3.0, Q_cons_i),
        ]:
            xi_c, _ = solve_xi_min_power(Pp_C, kB_c * PB_C1, Pe_C, Q_c)
            caseC_vals[ck].append(xi_c)
            if ck in caseC_ir_win and is_feasible_window(xi_c, x["xiA_max_cr_ir_kn"]):
                caseC_ir_win[ck] += 1
    kang_audit["caseC_exact_syn_ssc_ec_invariant_refit"] = {
        "rescaled_gamma_min_range": [float(min(gmin_C_all)), float(max(gmin_C_all))],
        "ir_torus_feasible_windows": caseC_ir_win,
        "calibrations": {
            ck: {
                "n_fin": sum(1 for v in arr if math.isfinite(v)),
                "n_infeas": sum(1 for v in arr if math.isinf(v)),
                "fin_med": float(np.median([v for v in arr if math.isfinite(v)])),
            }
            for ck, arr in caseC_vals.items()
        },
    }
    kang_audit["measured_tvar11_vs_default19_infeasible"] = {
        grp_lbl: {
            "N": len(sub_g),
            "CaseA": {cal: sum(1 for x in sub_g if x[f"st_{cal}_caseA"] == "infeasible") for cal in ("gs13", "w10", "in_ic")},
            "CaseB": {cal: sum(1 for x in sub_g if x[f"st_{cal}_caseB"] == "infeasible") for cal in ("gs13", "w10", "in_ic")},
        }
        for grp_lbl, sub_g in [
            ("measured_tvar_11", [x for x in per_src if not math.isnan(raw_by_j[x["j2000_name"]]["t_var_day"])]),
            ("default_1d_19", [x for x in per_src if math.isnan(raw_by_j[x["j2000_name"]]["t_var_day"])]),
        ]
    }
    print(f"  [R1 AUDIT] Infeasible counts (Case A / Case B / Direct T1 / Published): {kang_audit['case_sensitivity_infeasible']}")

    # Feasible windows using is_feasible_window (rejects inf <= inf!)
    win_summary = {}
    for tag, cols_map in [
        ("CaseA", {"GS13": "xiA_min_gs13_caseA", "W10": "xiA_min_w10_caseA", "InIC": "xiA_min_in_ic_caseA"}),
        ("CaseB", {"GS13": "xiA_min_gs13_caseB", "W10": "xiA_min_w10_caseB", "InIC": "xiA_min_in_ic_caseB"}),
        ("Published", {"GS13": "xiA_min_gs13_2s", "W10": "xiA_min_w10", "InIC": "xiA_min_in_ic"}),
    ]:
        win_summary[tag] = {}
        for cal_k, lo_col in cols_map.items():
            win_summary[tag][cal_k] = {
                "BLR_KN": sum(1 for x in per_src if is_feasible_window(x[lo_col], x["xiA_max_cr_blr_kn"])),
                "IR_KN": sum(1 for x in per_src if is_feasible_window(x[lo_col], x["xiA_max_cr_ir_kn"])),
                "Tav1": sum(1 for x in per_src if is_feasible_window(x[lo_col], x["xiA_max_tav_e1"])),
            }
    print(f"  Feasible windows (finite xi_min <= xi_max): {win_summary}")

    # Monte Carlo hierarchical systematic propagation + convergence check (PRIMARY: Case A & Case B!)
    logPp0 = np.array([r["log10_Pp_1s"] for r in rows]) + math.log10(2.0)
    errPp0 = np.array([r["log10_Pp_1s_err"] for r in rows])
    logPB = np.array([r["log10_PB_1s"] for r in rows]) + math.log10(2.0)
    errPB = np.array([r["log10_PB_1s_err"] for r in rows])
    logPe = np.array([r["log10_Pe_1s"] for r in rows]) + math.log10(2.0)
    errPe = np.array([r["log10_Pe_1s_err"] for r in rows])
    logL151 = np.log10(L151_arr)
    opz_a = np.array([1.0 + r["z"] for r in rows])

    def run_mc(N_mc, seed, f_duty_lo=1.0, f_lobe_lo=1.0, cal="ineson_ic", z_fix=None):
        rng = np.random.default_rng(seed)
        kappa_B = rng.uniform(4.0 / 3.0, 2.0, size=N_mc)
        f_duty = 10.0 ** rng.uniform(math.log10(f_duty_lo), 0.0, size=N_mc) if f_duty_lo < 1.0 else np.ones(N_mc)
        f_lobe = rng.uniform(f_lobe_lo, 1.0, size=N_mc) if f_lobe_lo < 1.0 else np.ones(N_mc)
        if z_fix == "CaseA":
            s_p0, s_pb, s_pe = -2.0 * np.log10(opz_a), -2.0 * np.log10(opz_a), -2.0 * np.log10(opz_a)
        elif z_fix == "CaseB":
            s_p0, s_pb, s_pe = +1.0 * np.log10(opz_a), -2.0 * np.log10(opz_a), +1.0 * np.log10(opz_a)
        else:
            s_p0, s_pb, s_pe = np.zeros(30), np.zeros(30), np.zeros(30)

        p0 = 10.0 ** ((logPp0 + s_p0)[None, :] + rng.normal(0.0, 1.0, (N_mc, 30)) * errPp0[None, :])
        pb = kappa_B[:, None] * (10.0 ** ((logPB + s_pb)[None, :] + rng.normal(0.0, 1.0, (N_mc, 30)) * errPB[None, :]))
        pe = 10.0 ** ((logPe + s_pe)[None, :] + rng.normal(0.0, 1.0, (N_mc, 30)) * errPe[None, :])

        # Lobe power calibration (N_mc, 30)
        if cal == "ineson_ic":
            slope = rng.normal(0.89, 0.09, size=(N_mc, 1))
            scat = rng.normal(0.0, 0.30, size=(N_mc, 30))  # ~0.3 dex IC scatter
            Q = (5.0e46 * (10.0 ** ((logL151[None, :] - 28.0) * slope + scat))) * f_lobe[:, None] / f_duty[:, None]
        elif cal == "willott_5_20":
            fW = rng.uniform(5.0, 20.0, size=(N_mc, 1))
            Q = (3.0e45 * (fW ** 1.5) * (10.0 ** ((logL151[None, :] - 28.0) * (6.0 / 7.0)))) * f_lobe[:, None] / f_duty[:, None]
        elif cal == "willott_1_20":
            fW = rng.uniform(1.0, 20.0, size=(N_mc, 1))
            Q = (3.0e45 * (fW ** 1.5) * (10.0 ** ((logL151[None, :] - 28.0) * (6.0 / 7.0)))) * f_lobe[:, None] / f_duty[:, None]
        elif cal == "gs16":
            scat = rng.normal(0.0, 0.60, size=(N_mc, 30))  # GS16 0.6 dex intrinsic scatter
            Q_anc = ph.Q_lobe_ineson2017_ic(L151_med)
            Q = (Q_anc * (10.0 ** ((logL151[None, :] - math.log10(L151_med)) * 0.3 + scat))) * f_lobe[:, None] / f_duty[:, None]
        else:
            raise ValueError(cal)

        rem = Q - pb - pe
        infeas = rem <= 0.0
        xi_req = np.where(infeas, np.inf, np.maximum(1.0, p0 / np.maximum(rem, 1e-30)))
        med_src = np.median(xi_req, axis=1)
        infeas_frac = float(np.mean(infeas))
        med_infeas_frac = float(np.mean(~np.isfinite(med_src)))
        uncon_frac = float(np.mean(xi_req <= 1.00001))
        s_all = np.sort(med_src)
        def _q(p):
            v = float(s_all[min(len(s_all) - 1, int(p * len(s_all)))])
            return v if math.isfinite(v) else None
        fin_med = med_src[np.isfinite(med_src)]
        q05, q16, q50, q84, q95 = np.percentile(np.log10(fin_med), [5, 16, 50, 84, 95])
        return {
            "N_mc": N_mc, "z_fix": z_fix or "published", "cal": cal, "f_duty_lo": f_duty_lo, "f_lobe_lo": f_lobe_lo,
            "infeas_draw_frac": infeas_frac, "med_infeas_frac": med_infeas_frac,
            "uncon_draw_frac": uncon_frac,
            "all_draw_q05": _q(0.05), "all_draw_q16": _q(0.16), "all_draw_q50": _q(0.50),
            "all_draw_q84": _q(0.84), "all_draw_q95": _q(0.95),
            "cond_fin_med_xiA": float(10**q50), "cond_fin_16": float(10**q16), "cond_fin_84": float(10**q84),
            "cond_fin_05": float(10**q05), "cond_fin_95": float(10**q95),
            "med_xiA": float(10**q50), "xiA_16": float(10**q16), "xiA_84": float(10**q84),
            "xiA_05": float(10**q05), "xiA_95": float(10**q95),
        }

    print("  --- MC Sample-Size Convergence (Ineson IC, f_duty in [0.1,1], Case B & Case A) ---")
    mc_conv_caseB = []
    mc_conv_caseA = []
    mc_conv_pub = []
    for nmc in [2000, 10000, 50000, 200000]:
        rb = run_mc(nmc, seed=42 + nmc, f_duty_lo=0.1, cal="ineson_ic", z_fix="CaseB")
        ra = run_mc(nmc, seed=142 + nmc, f_duty_lo=1.0, cal="ineson_ic", z_fix="CaseA")
        rp = run_mc(nmc, seed=242 + nmc, f_duty_lo=0.1, cal="ineson_ic", z_fix=None)
        mc_conv_caseB.append(rb)
        mc_conv_caseA.append(ra)
        mc_conv_pub.append(rp)
        print(f"    N_mc={nmc:6d}: CaseB(fd>=0.1) all_q50={rb['all_draw_q50']:.3f}, cond={rb['cond_fin_med_xiA']:.3f}, med_inf={rb['med_infeas_frac']:.3f} | CaseA(fd=1) all_q50={ra['all_draw_q50']:.3f}, cond={ra['cond_fin_med_xiA']:.3f}, med_inf={ra['med_infeas_frac']:.3f}")

    env_specs = [
        ("ineson_ic", 1.0, 1.0),
        ("ineson_ic", 0.1, 1.0),
        ("ineson_ic", 0.1, 0.3),
        ("willott_5_20", 1.0, 1.0),
        ("willott_5_20", 0.1, 1.0),
        ("willott_1_20", 1.0, 1.0),
        ("gs16", 1.0, 1.0),
        ("gs16", 0.1, 0.3),
    ]
    mc_env_caseA, mc_env_caseB, mc_env_pub = [], [], []
    for idx, (cal, fd, fl) in enumerate(env_specs):
        mc_env_caseA.append(run_mc(50000, 301 + idx, f_duty_lo=fd, f_lobe_lo=fl, cal=cal, z_fix="CaseA"))
        mc_env_caseB.append(run_mc(50000, 401 + idx, f_duty_lo=fd, f_lobe_lo=fl, cal=cal, z_fix="CaseB"))
        mc_env_pub.append(run_mc(50000, 101 + idx, f_duty_lo=fd, f_lobe_lo=fl, cal=cal, z_fix=None))

    for tag, env in [("PRIMARY Case A", mc_env_caseA), ("PRIMARY Case B", mc_env_caseB), ("Comparison Published", mc_env_pub)]:
        print(f"  --- MC Systematic Prior Envelope ({tag}, N_mc=50000) ---")
        for m in env:
            q50s = f"{m['all_draw_q50']:5.2f}" if m["all_draw_q50"] is not None else "  inf"
            print(f"    {m['cal']:13s} fd>={m['f_duty_lo']:.1f} fl>={m['f_lobe_lo']:.1f}: all_q50={q50s} | cond_fin={m['cond_fin_med_xiA']:5.2f} [{m['cond_fin_16']:4.2f}--{m['cond_fin_84']:5.2f}] | src_inf={m['infeas_draw_frac']:.3f} med_inf={m['med_infeas_frac']:.3f}")

    with open(os.path.join(OUT_DIR, "kang2014_mc_summary.json"), "w") as f:
        json.dump(
            {
                "kang_table2_audit": kang_audit,
                "deterministic_summary": det_summary,
                "feasible_windows": win_summary,
                "convergence_caseA_fd1": mc_conv_caseA,
                "convergence_caseB_fd01": mc_conv_caseB,
                "convergence_published_comparison": mc_conv_pub,
                "systematic_envelope_caseA": mc_env_caseA,
                "systematic_envelope_caseB": mc_env_caseB,
                "published_comparison_envelope": mc_env_pub,
            },
            f,
            indent=2,
        )

    return per_src, mc_env_caseA, mc_env_caseB, mc_env_pub


def part4_rodrigues2024_analysis():
    print("\n=== PART 4: Rodrigues et al. (2024) 324 Blazars — MAD/Edd/CR/Cooling/Hadronic ===")
    rows = load_rodrigues()
    mu_iso, w_iso, _ = ph.blr_angle_distribution(20, r_ratio=0.0, theta_blr_deg=90.0)
    # Near-shell BLR quadrature convergence using exact log-d^2 substitution vs n_mu=256 reference
    blr_quad_conv = []
    gg_t, pp_t = make_log_grid_pdf_pl(50.0, 1.0e4, 2.3, n_g=24)
    print("  --- [R2] BLR near-shell quadrature convergence (exact log-d^2 substitution, Gamma=15, H Ly-alpha) ---")
    for rr_t in [0.977, 1.01, 1.05, 1.10]:
        m_ref, w_ref, u_ref = ph.blr_angle_distribution(256, r_ratio=rr_t, theta_blr_deg=90.0)
        fz_ref, _ = ph.comoving_kn_rates_distribution(gg_t, pp_t, 15.0, 10.2, 0.0265 * u_ref, m_ref, w_ref, 16, 16)
        row_c = {"r_over_R_BLR": rr_t, "u_ref_256": u_ref, "fz_ref_256": fz_ref}
        for nq in [16, 32, 64, 128]:
            mq, wq, uq = ph.blr_angle_distribution(nq, r_ratio=rr_t, theta_blr_deg=90.0)
            fzq, _ = ph.comoving_kn_rates_distribution(gg_t, pp_t, 15.0, 10.2, 0.0265 * uq, mq, wq, 16, 16)
            row_c[f"u_err_{nq}"] = (uq - u_ref) / u_ref
            row_c[f"fz_err_{nq}"] = (fzq - fz_ref) / abs(fz_ref)
        blr_quad_conv.append(row_c)
        print(f"    r={rr_t:.3f}: u_err(32)={row_c['u_err_32']:+.2e} | fz_err(16)={row_c['fz_err_16']:+.2e}, fz_err(32)={row_c['fz_err_32']:+.2e}, fz_err(64)={row_c['fz_err_64']:+.2e}")

    # He II Ly-alpha (40.8 eV, 0.05 L_disk per Rodrigues+ 2024 Sec 2.3) check at r=1.2, Gamma=15
    m_12, w_12, u_12 = ph.blr_angle_distribution(32, r_ratio=1.2, theta_blr_deg=90.0)
    fz_h12, _ = ph.comoving_kn_rates_distribution(gg_t, pp_t, 15.0, 10.2, 0.0265 * u_12, m_12, w_12, 16, 16)
    fz_he12, _ = ph.comoving_kn_rates_distribution(gg_t, pp_t, 15.0, 40.8, 0.5 * 0.0265 * u_12, m_12, w_12, 16, 16)
    print(f"  [R2] He II Ly-alpha (40.8 eV, 0.05 L_d) at r=1.2, G=15: |fz_HeII|/|fz_H| = {abs(fz_he12)/abs(fz_h12):.3f} ({abs(fz_he12)/(abs(fz_h12)+abs(fz_he12)):.3f} of total BLR drag)")

    # Exact full-KN cooled steady-state Compton-rocket upper bound for FSRQs (H+He II BLR + IR torus)
    # Rodrigues et al. (2024) AM^3 fits are cooled steady states; therefore ALL primary Compton-rocket
    # ceilings use the exact finite-volume KN-cooled steady-state electron distribution (physics.exact_ss_electron_distribution),
    # evaluated for BOTH dynamical-time choices: t_dyn_blob = Gamma * R_blob / c and t_dyn_diss = R_diss / (beta * c).
    # Relativistic proton power (Lp_p_inj) from the lepto-hadronic fits is included in MAD & Eddington budgets
    # at BOTH best-fit (Lp_p_inj_best) and 1-sigma minimum (Lp_p_inj_min), with Lp_p=0 kept as a leptonic baseline.
    tdyn_ratios = []
    r_blr_ratios = []
    t_psyn_over_tesc = []
    t_pg_blr_over_tesc = []
    t_pg_syn_over_tesc = []
    t_bh_ext_over_tesc = []
    pnu_over_pp_rel = []
    lnu3_over_lgam = []
    fss_over_fpulse = []
    mad14_exact_ss_inf = {"best_all": 0, "best_fsrq": 0, "best_bllac": 0, "min_all": 0, "min_fsrq": 0, "min_bllac": 0}
    knss_pe_audit = {"mad14_best_bnd": 0, "mad14_best_inf": 0, "mad14_min_bnd": 0, "mad14_min_inf": 0, "edd_best_inf": 0, "edd_min_inf": 0}
    bol_audit = {
        k: {"mad14_best_bnd": 0, "mad14_best_inf": 0, "mad14_min_bnd": 0, "mad14_min_inf": 0,
            "edd_best_bnd": 0, "edd_best_inf": 0, "edd_min_bnd": 0, "edd_min_inf": 0}
        for k in ("pe_inj_fsrq", "pe_inj_bllac", "pe_inj_all", "pmax_fsrq", "pmax_bllac", "pmax_all")
    }
    fsrq_tr_0_min = {}
    fsrq_tr_0_best = {}
    tau_gl16, w_gl16 = np.polynomial.laguerre.laggauss(16)
    c_th_cool = (4.0 / 3.0) * ph.SIGMA_T * ph.C_LIGHT / ph.M_E_C2_ERG
    kn_ss_gm_ratios = []
    kn_ss_fz_ratios = []
    fv_econs_errs = []
    uncooled_lrad_over_linj = []
    cooled_lrad_over_linj = []
    cooled_q_cd = []
    llat_over_lec_bol = []
    gl16_xi_blob = []
    gl16_xi_diss = []
    gl16_feas = {"blob_best": 0, "blob_min": 0, "diss_best": 0, "diss_min": 0}
    ssc_feas = {"blob_best": 0, "blob_min": 0, "diss_best": 0, "diss_min": 0}
    gt09_feas = {"blob_best": 0, "blob_min": 0, "diss_best": 0, "diss_min": 0, "xi_blob_fin": [], "xi_diss_fin": []}
    uncooled_feas = {"blob_best": 0, "blob_min": 0, "blob_mag_best": 0, "blob_mag_min": 0,
                     "blob_prel_best": 0, "blob_prel_min": 0, "blob_mp_best": 0, "blob_mp_min": 0,
                     "diss_best": 0, "diss_min": 0, "xi_blob_fin": [], "xi_diss_fin": []}
    pks2325_audit = {}
    max_xi_diff_best = 0.0
    max_xi_diff_min = 0.0
    n_viol_had_best = 0
    n_viol_had_min = 0
    n_edd_1s_rod_best = 0
    n_edd_1s_rod_min = 0
    out = []
    for r in rows:
        R = r["R_blob_cm"]
        B = r["B_G"]
        G = r["Gamma"]
        beta = math.sqrt(1.0 - 1.0 / (G * G))
        Lp_e = r["Lp_e_inj_cgs"]
        Lp_p_best = r["Lp_p_inj_best_cgs"]
        Lp_p_min = r["Lp_p_inj_min_cgs"]
        gmin = r["gamma_e_min"]
        gmax = r["gamma_e_max"]
        ae = r["alpha_e"]
        Ld = r["L_disk_cgs"]
        Rblr = r["R_BLR_cm"]
        Rdiss = r["R_diss_cm"]
        Mbh = r["M_BH_Msun"]
        Ledd = ph.L_EDD_PER_MSUN * Mbh
        z = r["z"]
        cls = r["blazar_class"]
        is_fsrq = cls in ("FSRQ", "NLS1")

        # Exact single power-law moments
        g_mean, g2_mean = ph.single_pl_moments(gmin, gmax, ae)
        t_esc = R / ph.C_LIGHT
        # Comoving injected electron energy & number density (spherical blob V' = 4/3 pi R^3)
        Up_e_inj = 3.0 * Lp_e / (4.0 * math.pi * R * R * ph.C_LIGHT)
        np_e = Up_e_inj / (g_mean * ph.M_E_C2_ERG)
        Up_B = B * B / (8.0 * math.pi)
        Up_p0 = np_e * ph.M_P_C2_ERG

        # External radiation fields (Ghisellini & Tavecchio 2009 / Rodrigues 2024 Sec 2.3)
        U_blr_0 = 0.1 * Ld / (4.0 * math.pi * ph.C_LIGHT * Rblr * Rblr) if Rblr > 0 else 0.0
        R_torus = 2.5e18 * math.sqrt(max(Ld, 1e35) / 1.0e45)
        U_torus = 0.5 * Ld / (4.0 * math.pi * ph.C_LIGHT * R_torus * R_torus) if is_fsrq else 0.0
        U_ext_tot_lab = (U_blr_0 / (1.0 + (Rdiss / Rblr) ** 3) + U_torus) if (is_fsrq and Rblr > 0 and Rdiss > 0) else U_torus
        Up_ext = (G * G) * (1.0 + (beta * beta) / 3.0) * U_ext_tot_lab

        # Relativistic proton energy density & full slow-cooling check (synchrotron + BLR H/HeII p-gamma + internal syn p-gamma)
        Up_p_rel_best = 3.0 * Lp_p_best / (4.0 * math.pi * R * R * ph.C_LIGHT)
        Up_p_rel_min = 3.0 * Lp_p_min / (4.0 * math.pi * R * R * ph.C_LIGHT)
        if Lp_p_best > 0.0:
            gp_max = r["gamma_p_max"]
            t_psyn = ((ph.M_P / ph.M_E) ** 3) * (3.0 * ph.M_E_C2_ERG) / (
                4.0 * ph.SIGMA_T * ph.C_LIGHT * max(Up_B, 1e-30) * gp_max
            )
            t_psyn_over_tesc.append(t_psyn / t_esc)
            if is_fsrq and Rblr > 0 and Rdiss > 0:
                U_blr_H = U_blr_0 / (1.0 + (Rdiss / Rblr) ** 3)
                Up_H = G * G * (1.0 + beta * beta / 3.0) * U_blr_H
                rate_pg = 0.0
                if 2.0 * gp_max * G * 10.2 >= 1.45e8:
                    rate_pg += ph.C_LIGHT * 1.0e-28 * (Up_H / (G * 10.2 * ph.EV_TO_ERG))
                if 2.0 * gp_max * G * 40.8 >= 1.45e8:
                    rate_pg += ph.C_LIGHT * 1.0e-28 * (0.5 * Up_H / (G * 40.8 * ph.EV_TO_ERG))
                if rate_pg > 0.0:
                    t_pg_blr_over_tesc.append((1.0 / rate_pg) / t_esc)
                # Conservative peak-cross-section Bethe-Heitler (p gamma -> p e+ e-) on BLR H/HeII + IR torus (sigma*kappa_max = 8e-31 cm^2)
                rate_bh = 0.0
                if 2.0 * gp_max * G * 10.2 >= 1.022e6:
                    rate_bh += ph.C_LIGHT * 8.0e-31 * (Up_H / (G * 10.2 * ph.EV_TO_ERG))
                if 2.0 * gp_max * G * 40.8 >= 1.022e6:
                    rate_bh += ph.C_LIGHT * 8.0e-31 * (0.5 * Up_H / (G * 40.8 * ph.EV_TO_ERG))
                Up_ir = G * G * (1.0 + beta * beta / 3.0) * U_torus
                if U_torus > 0.0 and 2.0 * gp_max * G * 0.3 >= 1.022e6:
                    rate_bh += ph.C_LIGHT * 8.0e-31 * (Up_ir / (G * 0.3 * ph.EV_TO_ERG))
                if rate_bh > 0.0:
                    t_bh_ext_over_tesc.append((1.0 / rate_bh) / t_esc)
            E_th_eV = 1.45e8 / (2.0 * gp_max)
            E_syn_max_eV = 1.74e-8 * B * (gmax * gmax)
            if E_syn_max_eV >= E_th_eV:
                Up_syn_cap = (3.0 * Lp_e * (Up_B / max(Up_B + Up_ext, 1e-30))) / (4.0 * math.pi * R * R * ph.C_LIGHT)
                np_syn_th = Up_syn_cap / (E_th_eV * ph.EV_TO_ERG)
                t_pg_syn_over_tesc.append((1.0 / (ph.C_LIGHT * 1.0e-28 * max(np_syn_th, 1e-30))) / t_esc)
        if 0.5 * (G * G) * Lp_p_best > Ledd:
            n_edd_1s_rod_best += 1
        if 0.5 * (G * G) * Lp_p_min > Ledd:
            n_edd_1s_rod_min += 1

        # TWO-SIDED physical jet powers (cylindrical jet 2 * pi R^2 G^2 beta c U'):
        pref_cyl = 2.0 * math.pi * R * R * (G * G) * beta * ph.C_LIGHT
        PB_k53 = pref_cyl * (5.0 / 3.0) * Up_B
        Pe_inj = pref_cyl * Up_e_inj          # = 1.5 * G^2 * beta * Lp_e
        Pp0 = pref_cyl * Up_p0
        Pp_rel_best = pref_cyl * Up_p_rel_best  # = 1.5 * G^2 * beta * Lp_p_best
        Pp_rel_min = pref_cyl * Up_p_rel_min    # = 1.5 * G^2 * beta * Lp_p_min
        # Sensitivity: two-sided Rodrigues Sec. 3.2 geometry factor g_geom = 1.0 (G^2 * beta * L')
        Pp0_g1 = Pp0 / 1.5
        Pp_rel_best_g1 = Pp_rel_best / 1.5
        Pp_rel_min_g1 = Pp_rel_min / 1.5

        # Observed gamma-ray radiative power estimate (two-sided lower bound from Fermi-LAT only)
        DL = ph.lum_dist_cm(z)
        L_gam_iso = 4.0 * math.pi * DL * DL * r["fermi_flux_cgs"]
        Pr_lat_2s = 2.0 * (4.0 / 3.0) * L_gam_iso / (G * G)
        if Lp_p_best > 0.0:
            L_numu_iso = 4.0 * math.pi * DL * DL * r["nu_mu_flux_best_cgs"]
            P_nu_all_2s = 2.0 * (4.0 / 3.0) * (3.0 * L_numu_iso) / (G * G)
            pnu_over_pp_rel.append(P_nu_all_2s / max(Pp_rel_best, 1e-30))
            lnu3_over_lgam.append((3.0 * L_numu_iso) / max(L_gam_iso, 1e-30))

        # Single-age (t = t_esc) number-conserving electron cooling proxy + exact steady-state sensitivity check
        Up_cool = Up_B + Up_ext
        g_cool = (3.0 * ph.M_E_C2_ERG) / (4.0 * ph.SIGMA_T * ph.C_LIGHT * max(Up_cool, 1e-30) * t_esc)
        f_cool = ph.cooled_electron_steady_state_ratio(gmin, gmax, ae, max(g_cool, 1.0))
        f_cool_ss = ph.cooled_electron_exact_ss_ratio(gmin, gmax, ae, max(g_cool, 1.0))
        fss_over_fpulse.append(f_cool_ss / f_cool)
        Pe_ss = Pe_inj * f_cool
        Pe_exact_ss = Pe_inj * f_cool_ss
        if (PB_k53 + Pe_exact_ss + Pr_lat_2s + Pp_rel_best) >= 14.0 * Ld:
            mad14_exact_ss_inf["best_all"] += 1
            if cls == "FSRQ": mad14_exact_ss_inf["best_fsrq"] += 1
            if cls in ("LBL", "IBL", "HBL"): mad14_exact_ss_inf["best_bllac"] += 1
        if (PB_k53 + Pe_exact_ss + Pr_lat_2s + Pp_rel_min) >= 14.0 * Ld:
            mad14_exact_ss_inf["min_all"] += 1
            if cls == "FSRQ": mad14_exact_ss_inf["min_fsrq"] += 1
            if cls in ("LBL", "IBL", "HBL"): mad14_exact_ss_inf["min_bllac"] += 1

        # Exact bolometric lepton energy conservation audit: P_e_inj = P_e_ss + P_r_bol,e vs P_e_ss + P_r_LAT
        for p_lep_val, prefix in ((Pe_inj, "pe_inj"), (max(Pe_inj, Pe_ss + Pr_lat_2s), "pmax")):
            groups_hit = [f"{prefix}_all"]
            if cls == "FSRQ":
                groups_hit.append(f"{prefix}_fsrq")
            elif cls in ("LBL", "IBL", "HBL"):
                groups_hit.append(f"{prefix}_bllac")
            for gk in groups_hit:
                for p_rel_v, m_tag in ((Pp_rel_best, "best"), (Pp_rel_min, "min")):
                    for p_cap_v, c_tag in ((14.0 * Ld, "mad14"), (Ledd, "edd")):
                        pnc = PB_k53 + p_rel_v + p_lep_val
                        if pnc >= p_cap_v:
                            bol_audit[gk][f"{c_tag}_{m_tag}_inf"] += 1
                        elif pnc + Pp0 > p_cap_v:
                            bol_audit[gk][f"{c_tag}_{m_tag}_bnd"] += 1

        # Hadronic-fit relativistic proton density ceiling (xi <= n'_e / n'_{p,rel})
        gp_mean = math.nan
        xi_had_max_best = math.inf
        xi_had_max_1sig = math.inf
        if Lp_p_best > 0.0:
            gp_mean, _ = ph.single_pl_moments(r["gamma_p_min"], r["gamma_p_max"], r["alpha_p"])
            np_rel_best = Up_p_rel_best / (gp_mean * ph.M_P_C2_ERG)
            xi_had_max_best = np_e / np_rel_best
        if Lp_p_min > 0.0:
            np_rel_min = Up_p_rel_min / (gp_mean * ph.M_P_C2_ERG)
            xi_had_max_1sig = np_e / np_rel_min

        # MAD / Blandford-Znajek & Eddington ceilings
        Pcap_mad14 = 14.0 * Ld
        Pcap_mad5 = 5.0 * Ld
        Pcap_mad30 = 30.0 * Ld
        Pcap_edd = Ledd

        # PRIMARY: Lepto-hadronic best-fit (Lp_p_inj_best included)
        xi_mad14_best, st_mad14_best = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_best, Pcap_mad14)
        xi_mad14_g1_best, st_mad14_g1_best = solve_xi_min_power(Pp0_g1, PB_k53, Pe_ss / 1.5 + Pr_lat_2s + Pp_rel_best_g1, Pcap_mad14)
        xi_mad5_best, st_mad5_best = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_best, Pcap_mad5)
        xi_mad30_best, st_mad30_best = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_best, Pcap_mad30)
        xi_edd_best, st_edd_best = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_best, Pcap_edd)

        # PRIMARY: Lepto-hadronic 1-sigma minimum (Lp_p_inj_min included)
        xi_mad14_min, st_mad14_min = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_min, Pcap_mad14)
        xi_mad14_g1_min, st_mad14_g1_min = solve_xi_min_power(Pp0_g1, PB_k53, Pe_ss / 1.5 + Pr_lat_2s + Pp_rel_min_g1, Pcap_mad14)
        xi_mad5_min, st_mad5_min = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_min, Pcap_mad5)
        xi_mad30_min, st_mad30_min = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_min, Pcap_mad30)
        xi_edd_min, st_edd_min = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_min, Pcap_edd)

        # COMPARISON: Leptonic-only baseline (Lp_p_inj omitted)
        xi_mad14_lep0, st_mad14_lep0 = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s, Pcap_mad14)
        xi_mad14_g1_lep0, _ = solve_xi_min_power(Pp0_g1, PB_k53, Pe_ss / 1.5 + Pr_lat_2s, Pcap_mad14)
        xi_mad5_lep0, _ = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s, Pcap_mad5)
        xi_mad30_lep0, _ = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s, Pcap_mad30)
        xi_edd_lep0, st_edd_lep0 = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s, Pcap_edd)

        if cls == "FSRQ":
            k_0m = f"{st_mad14_lep0}->{st_mad14_min}"
            k_0b = f"{st_mad14_lep0}->{st_mad14_best}"
            fsrq_tr_0_min[k_0m] = fsrq_tr_0_min.get(k_0m, 0) + 1
            fsrq_tr_0_best[k_0b] = fsrq_tr_0_best.get(k_0b, 0) + 1

        # Exact ion-number decomposition check for A=1: Pp_cold + Pp_rel = Pp0/xi + Pp_rel*(1 - 1/<gamma_p>)
        if math.isfinite(xi_mad14_best) and Lp_p_best > 0.0:
            xi_ex_b, _ = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_best * (1.0 - 1.0 / gp_mean), Pcap_mad14)
            max_xi_diff_best = max(max_xi_diff_best, abs(xi_ex_b - xi_mad14_best) / xi_mad14_best)
            if xi_ex_b > xi_had_max_best:
                n_viol_had_best += 1
        if math.isfinite(xi_mad14_min) and Lp_p_min > 0.0:
            xi_ex_m, _ = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s + Pp_rel_min * (1.0 - 1.0 / gp_mean), Pcap_mad14)
            max_xi_diff_min = max(max_xi_diff_min, abs(xi_ex_m - xi_mad14_min) / xi_mad14_min)
            if xi_ex_m > xi_had_max_1sig:
                n_viol_had_min += 1

        # Tavecchio+ (2025) Eq. (7) shock-energy upper bound (using delta_nth, NOT Doppler!)
        xi_tav_e1 = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=1.0, eps_e=1.0, Gamma_u=2.0)
        xi_tav_e01_hyb = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=0.1, eps_e=0.1, Gamma_u=2.0)

        # Exact full-KN COOLED STEADY-STATE Compton-rocket upper bound for FSRQs (H+He II BLR + IR torus)
        # Evaluated for BOTH dynamical-time choices: t_dyn_blob = Gamma * R_blob / c and t_dyn_diss = R_diss / (beta * c).
        t_dyn_blob = G * t_esc
        t_dyn_diss = (Rdiss / (beta * ph.C_LIGHT)) if Rdiss > 0 else t_dyn_blob
        g_mean_ss_kn = math.nan
        fz_ss_over_inj = math.nan
        xi_cr_blr_90_H = math.inf
        xi_cr_blr_90 = math.inf
        xi_cr_blr_90_mag = math.inf
        xi_cr_blr_90_prel_best = math.inf
        xi_cr_blr_90_prel_min = math.inf
        xi_cr_blr_90_mag_prel_best = math.inf
        xi_cr_blr_90_mag_prel_min = math.inf
        xi_cr_blr_30 = math.inf
        xi_cr_blr_30_prel_best = math.inf
        xi_cr_blr_30_prel_min = math.inf
        xi_cr_blr_90_diss = math.inf
        xi_cr_blr_90_diss_mag = math.inf
        xi_cr_blr_90_diss_prel_best = math.inf
        xi_cr_blr_90_diss_prel_min = math.inf
        xi_cr_blr_90_diss_mag_prel_best = math.inf
        xi_cr_blr_90_diss_mag_prel_min = math.inf
        xi_cr_blr_30_diss = math.inf
        xi_cr_blr_30_diss_prel_best = math.inf
        xi_cr_blr_30_diss_prel_min = math.inf
        xi_cr_ir = math.inf
        xi_cr_blr_90_uncooled = math.inf
        xi_cr_blr_90_diss_uncooled = math.inf
        if is_fsrq and Rblr > 0 and Rdiss > 0:
            rr = Rdiss / Rblr
            if cls == "FSRQ":
                r_blr_ratios.append(rr)
                tdyn_ratios.append(t_dyn_diss / t_dyn_blob)
            gg, pp = make_log_grid_pdf_pl(gmin, gmax, ae, n_g=32)
            # Exact log-d^2 substitution reaches <1e-6 near-shell accuracy with n_mu=32!
            m90, w90, u90 = ph.blr_angle_distribution(32, r_ratio=rr, theta_blr_deg=90.0)
            m30, w30, u30 = ph.blr_angle_distribution(32, r_ratio=rr, theta_blr_deg=30.0)
            g_floor = 1.001
            if gmin > 1.02:
                g_low = np.geomspace(g_floor, gmin, 16, endpoint=False)
                g_tab = np.concatenate([g_low, gg])
                idx0 = len(g_low)
            else:
                g_tab = gg
                idx0 = 0

            # Vectorized exact KN rates (agrees with single-gamma to ~5e-16, 6x faster)
            fz_H_arr, d_H_arr = ph.comoving_kn_rates_batch(g_tab, G, 10.2, U_blr_0 * u90, m90, w90, 16, 16, thomson_only=False)
            fz_He_arr, d_He_arr = ph.comoving_kn_rates_batch(g_tab, G, 40.8, 0.5 * U_blr_0 * u90, m90, w90, 16, 16, thomson_only=False)
            fz_ir_arr, d_ir_arr = ph.comoving_kn_rates_batch(g_tab, G, 0.3, U_torus, mu_iso, w_iso, 16, 16, thomson_only=False)
            fz30_H_arr, d30_H_arr = ph.comoving_kn_rates_batch(g_tab, G, 10.2, U_blr_0 * u30, m30, w30, 16, 16, thomson_only=False)
            fz30_He_arr, d30_He_arr = ph.comoving_kn_rates_batch(g_tab, G, 40.8, 0.5 * U_blr_0 * u30, m30, w30, 16, 16, thomson_only=False)

            g2_tab = g_tab * g_tab
            g2m1_tab = np.maximum(g2_tab - 1.0, 1e-12)
            gdot_syn = c_th_cool * Up_B * (g2_tab - 1.0)
            gdot_90 = gdot_syn + (d_H_arr + d_He_arr + d_ir_arr) / ph.M_E_C2_ERG
            gdot_90_H = gdot_syn + (d_H_arr + d_ir_arr) / ph.M_E_C2_ERG
            gdot_30 = gdot_syn + (d30_H_arr + d30_He_arr + d_ir_arr) / ph.M_E_C2_ERG

            fz90_tot_tab = fz_H_arr + fz_He_arr + fz_ir_arr
            fz90_H_tot_tab = fz_H_arr + fz_ir_arr
            fz30_tot_tab = fz30_H_arr + fz30_He_arr + fz_ir_arr

            # Exact finite-volume steady-state continuity grid (60 low + 120 high bins)
            if gmin > 1.02:
                g_edges = np.concatenate([np.geomspace(g_floor, gmin, 60, endpoint=False), np.geomspace(gmin, gmax, 120)])
            else:
                g_edges = np.geomspace(gmin, gmax, 120)
            ln_g_tab = np.log(g_tab)
            ln_g_edges = np.log(g_edges)
            g2m1_edges = g_edges * g_edges - 1.0

            def _fv_avg(gdot_tab, fz_tab):
                gd_e = np.interp(ln_g_edges, ln_g_tab, gdot_tab / g2m1_tab) * g2m1_edges
                g_mid, P_bin, P_cold = ph.exact_ss_electron_distribution(g_edges, gd_e, gmin, gmax, ae, t_esc)
                fz_mid = np.interp(np.log(g_mid), ln_g_tab, fz_tab / g2_tab) * (g_mid * g_mid)
                fz_avg = float(np.sum(P_bin * fz_mid) + P_cold * fz_tab[0])
                gm_avg = float(np.sum(P_bin * g_mid) + P_cold * g_floor)
                return fz_avg, gm_avg, g_mid, P_bin, P_cold, gd_e

            fz90_ss, gm90_ss, g_mid_90, P_bin_90, P_cold_90, gd_e_90 = _fv_avg(gdot_90, fz90_tot_tab)
            fz90_H_ss, gm90_H_ss, _, _, _, _ = _fv_avg(gdot_90_H, fz90_H_tot_tab)
            fz30_ss, gm30_ss, _, _, _, _ = _fv_avg(gdot_30, fz30_tot_tab)
            fz_ir_mid = np.interp(np.log(g_mid_90), ln_g_tab, fz_ir_arr / g2_tab) * (g_mid_90 * g_mid_90)
            fz_ir_ss = float(np.sum(P_bin_90 * fz_ir_mid) + P_cold_90 * fz_ir_arr[0])

            g_mean_ss_kn = gm90_ss
            fz90_inj = float(np.sum(pp * fz90_tot_tab[idx0:]))
            if abs(fz90_inj) > 0.0:
                fz_ss_over_inj = abs(fz90_ss) / abs(fz90_inj)

            inv_ne = 1.0 / max(np_e, 1e-30)
            # PRIMARY: Cooled steady-state CR ceilings under t_dyn_blob = Gamma * R_blob / c
            xi_cr_blr_90_H = ph.cr_xi_over_A_max(fz90_H_ss, gm90_H_ss, G, t_dyn_blob, delta_frac=0.5)
            xi_cr_blr_90 = ph.cr_xi_over_A_max(fz90_ss, gm90_ss, G, t_dyn_blob, delta_frac=0.5)
            xi_cr_blr_90_mag = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_blob, delta_frac=0.5,
                u_B_over_n_e=Up_B * inv_ne, kappa_B=5.0 / 3.0,
            )
            xi_cr_blr_90_prel_best = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_blob, delta_frac=0.5,
                u_p_rel_over_n_e=Up_p_rel_best * inv_ne,
            )
            xi_cr_blr_90_prel_min = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_blob, delta_frac=0.5,
                u_p_rel_over_n_e=Up_p_rel_min * inv_ne,
            )
            xi_cr_blr_90_mag_prel_best = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_blob, delta_frac=0.5,
                u_B_over_n_e=Up_B * inv_ne, kappa_B=5.0 / 3.0,
                u_p_rel_over_n_e=Up_p_rel_best * inv_ne,
            )
            xi_cr_blr_90_mag_prel_min = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_blob, delta_frac=0.5,
                u_B_over_n_e=Up_B * inv_ne, kappa_B=5.0 / 3.0,
                u_p_rel_over_n_e=Up_p_rel_min * inv_ne,
            )
            xi_cr_blr_30 = ph.cr_xi_over_A_max(fz30_ss, gm30_ss, G, t_dyn_blob, delta_frac=0.5)
            xi_cr_blr_30_prel_best = ph.cr_xi_over_A_max(
                fz30_ss, gm30_ss, G, t_dyn_blob, delta_frac=0.5,
                u_p_rel_over_n_e=Up_p_rel_best * inv_ne,
            )
            xi_cr_blr_30_prel_min = ph.cr_xi_over_A_max(
                fz30_ss, gm30_ss, G, t_dyn_blob, delta_frac=0.5,
                u_p_rel_over_n_e=Up_p_rel_min * inv_ne,
            )
            # PRIMARY: Cooled steady-state CR ceilings under t_dyn_diss = R_diss / (beta * c)
            xi_cr_blr_90_diss = ph.cr_xi_over_A_max(fz90_ss, gm90_ss, G, t_dyn_diss, delta_frac=0.5)
            xi_cr_blr_90_diss_mag = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_diss, delta_frac=0.5,
                u_B_over_n_e=Up_B * inv_ne, kappa_B=5.0 / 3.0,
            )
            xi_cr_blr_90_diss_prel_best = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_diss, delta_frac=0.5,
                u_p_rel_over_n_e=Up_p_rel_best * inv_ne,
            )
            xi_cr_blr_90_diss_prel_min = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_diss, delta_frac=0.5,
                u_p_rel_over_n_e=Up_p_rel_min * inv_ne,
            )
            xi_cr_blr_90_diss_mag_prel_best = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_diss, delta_frac=0.5,
                u_B_over_n_e=Up_B * inv_ne, kappa_B=5.0 / 3.0,
                u_p_rel_over_n_e=Up_p_rel_best * inv_ne,
            )
            xi_cr_blr_90_diss_mag_prel_min = ph.cr_xi_over_A_max(
                fz90_ss, gm90_ss, G, t_dyn_diss, delta_frac=0.5,
                u_B_over_n_e=Up_B * inv_ne, kappa_B=5.0 / 3.0,
                u_p_rel_over_n_e=Up_p_rel_min * inv_ne,
            )
            xi_cr_blr_30_diss = ph.cr_xi_over_A_max(fz30_ss, gm30_ss, G, t_dyn_diss, delta_frac=0.5)
            xi_cr_blr_30_diss_prel_best = ph.cr_xi_over_A_max(
                fz30_ss, gm30_ss, G, t_dyn_diss, delta_frac=0.5,
                u_p_rel_over_n_e=Up_p_rel_best * inv_ne,
            )
            xi_cr_blr_30_diss_prel_min = ph.cr_xi_over_A_max(
                fz30_ss, gm30_ss, G, t_dyn_diss, delta_frac=0.5,
                u_p_rel_over_n_e=Up_p_rel_min * inv_ne,
            )
            xi_cr_ir = ph.cr_xi_over_A_max(fz_ir_ss, gm90_ss, G, t_dyn_blob, delta_frac=0.5)

            # Diagnostic comparisons (NOT used for primary ceilings):
            # (a) Uncooled injected spectrum (overstates drag, non-conservative for upper bound)
            xi_cr_blr_90_uncooled = ph.cr_xi_over_A_max(fz90_inj, g_mean, G, t_dyn_blob, delta_frac=0.5)
            xi_cr_blr_90_diss_uncooled = ph.cr_xi_over_A_max(fz90_inj, g_mean, G, t_dyn_diss, delta_frac=0.5)
            if cls == "FSRQ":
                kn_ss_gm_ratios.append(gm90_ss / g_mean)
                if math.isfinite(fz_ss_over_inj):
                    kn_ss_fz_ratios.append(fz_ss_over_inj)
                # Exact discrete FV energy conservation (<g>_ss + t_esc * <R_KN>_ss == <g>_inj) & radiative budget audit
                gdot_ec_tab = (d_H_arr + d_He_arr + d_ir_arr) / ph.M_E_C2_ERG
                ln_gm90 = np.log(g_mid_90)
                g2m1_m90 = g_mid_90 * g_mid_90 - 1.0
                gd_tot_m90 = np.interp(ln_gm90, ln_g_tab, gdot_90 / g2m1_tab) * g2m1_m90
                gd_syn_m90 = np.interp(ln_gm90, ln_g_tab, gdot_syn / g2m1_tab) * g2m1_m90
                gd_ec_m90 = np.interp(ln_gm90, ln_g_tab, gdot_ec_tab / g2m1_tab) * g2m1_m90
                rad_ss_g = t_esc * float(np.sum(P_bin_90 * gd_tot_m90))
                fv_econs_errs.append(abs((gm90_ss + rad_ss_g) - g_mean) / g_mean)
                uncooled_lrad_over_linj.append(t_esc * float(np.sum(pp * gdot_90[idx0:])) / g_mean)
                cooled_lrad_over_linj.append(rad_ss_g / g_mean)
                l_ec_p = Lp_e * (t_esc * float(np.sum(P_bin_90 * gd_ec_m90)) / g_mean)
                l_syn_p = Lp_e * (t_esc * float(np.sum(P_bin_90 * gd_syn_m90)) / g_mean)
                cooled_q_cd.append(l_ec_p / max(l_syn_p, 1e-30))
                llat_over_lec_bol.append(L_gam_iso / max((G ** 4) * l_ec_p, 1e-30))
                # Self-consistent KN-cooled steady-state Pe_knss check on MAD14 & Eddington counts
                Pe_knss = Pe_inj * (gm90_ss / g_mean)
                _, st_m_kb = solve_xi_min_power(Pp0, PB_k53, Pe_knss + Pr_lat_2s + Pp_rel_best, Pcap_mad14)
                _, st_m_km = solve_xi_min_power(Pp0, PB_k53, Pe_knss + Pr_lat_2s + Pp_rel_min, Pcap_mad14)
                _, st_e_kb = solve_xi_min_power(Pp0, PB_k53, Pe_knss + Pr_lat_2s + Pp_rel_best, Pcap_edd)
                _, st_e_km = solve_xi_min_power(Pp0, PB_k53, Pe_knss + Pr_lat_2s + Pp_rel_min, Pcap_edd)
                if st_m_kb == "bound": knss_pe_audit["mad14_best_bnd"] += 1
                if st_m_kb == "infeasible": knss_pe_audit["mad14_best_inf"] += 1
                if st_m_km == "bound": knss_pe_audit["mad14_min_bnd"] += 1
                if st_m_km == "infeasible": knss_pe_audit["mad14_min_inf"] += 1
                if st_e_kb == "infeasible": knss_pe_audit["edd_best_inf"] += 1
                if st_e_km == "infeasible": knss_pe_audit["edd_min_inf"] += 1

                # (b) Uncooled injected counts for audit traceability
                if math.isfinite(xi_cr_blr_90_uncooled): uncooled_feas["xi_blob_fin"].append(xi_cr_blr_90_uncooled)
                if math.isfinite(xi_cr_blr_90_diss_uncooled): uncooled_feas["xi_diss_fin"].append(xi_cr_blr_90_diss_uncooled)
                if is_feasible_window(xi_mad14_best, xi_cr_blr_90_uncooled): uncooled_feas["blob_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_cr_blr_90_uncooled): uncooled_feas["blob_min"] += 1
                if is_feasible_window(xi_mad14_best, xi_cr_blr_90_diss_uncooled): uncooled_feas["diss_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_cr_blr_90_diss_uncooled): uncooled_feas["diss_min"] += 1
                xi_u_mag = ph.cr_xi_over_A_max(fz90_inj, g_mean, G, t_dyn_blob, delta_frac=0.5, u_B_over_n_e=Up_B * inv_ne, kappa_B=5.0 / 3.0)
                xi_u_pb = ph.cr_xi_over_A_max(fz90_inj, g_mean, G, t_dyn_blob, delta_frac=0.5, u_p_rel_over_n_e=Up_p_rel_best * inv_ne)
                xi_u_pm = ph.cr_xi_over_A_max(fz90_inj, g_mean, G, t_dyn_blob, delta_frac=0.5, u_p_rel_over_n_e=Up_p_rel_min * inv_ne)
                xi_u_mpb = ph.cr_xi_over_A_max(fz90_inj, g_mean, G, t_dyn_blob, delta_frac=0.5, u_B_over_n_e=Up_B * inv_ne, kappa_B=5.0 / 3.0, u_p_rel_over_n_e=Up_p_rel_best * inv_ne)
                xi_u_mpm = ph.cr_xi_over_A_max(fz90_inj, g_mean, G, t_dyn_blob, delta_frac=0.5, u_B_over_n_e=Up_B * inv_ne, kappa_B=5.0 / 3.0, u_p_rel_over_n_e=Up_p_rel_min * inv_ne)
                if is_feasible_window(xi_mad14_best, xi_u_mag): uncooled_feas["blob_mag_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_u_mag): uncooled_feas["blob_mag_min"] += 1
                if is_feasible_window(xi_mad14_best, xi_u_pb): uncooled_feas["blob_prel_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_u_pm): uncooled_feas["blob_prel_min"] += 1
                if is_feasible_window(xi_mad14_best, xi_u_mpb): uncooled_feas["blob_mp_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_u_mpm): uncooled_feas["blob_mp_min"] += 1

                # (c) Coarse 16-pt Gauss-Laguerre prototype comparison (shows fast-cooling small-tau blindspot)
                inv_r_cool = g_tab / np.maximum(gdot_90 * t_esc, 1e-99)
                dln_tab = np.diff(ln_g_tab)
                tau_from_top = np.zeros_like(g_tab)
                tau_from_top[:-1] = np.cumsum((0.5 * (inv_r_cool[:-1] + inv_r_cool[1:]) * dln_tab)[::-1])[::-1]
                tau_mat = tau_from_top[idx0:, None] + tau_gl16[None, :]
                ln_g_mat = np.interp(tau_mat, tau_from_top[::-1], ln_g_tab[::-1], right=ln_g_tab[0])
                g_mat = np.exp(ln_g_mat)
                fz_mat = np.interp(ln_g_mat, ln_g_tab, fz90_tot_tab / g2_tab) * (g_mat * g_mat)
                fz_gl16 = float(np.sum(pp[:, None] * w_gl16[None, :] * fz_mat))
                gm_gl16 = float(np.sum(pp[:, None] * w_gl16[None, :] * g_mat))
                xi_gl_blob = ph.cr_xi_over_A_max(fz_gl16, gm_gl16, G, t_dyn_blob, delta_frac=0.5)
                xi_gl_diss = ph.cr_xi_over_A_max(fz_gl16, gm_gl16, G, t_dyn_diss, delta_frac=0.5)
                if math.isfinite(xi_gl_blob): gl16_xi_blob.append(xi_gl_blob)
                if math.isfinite(xi_gl_diss): gl16_xi_diss.append(xi_gl_diss)
                if is_feasible_window(xi_mad14_best, xi_gl_blob): gl16_feas["blob_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_gl_blob): gl16_feas["blob_min"] += 1
                if is_feasible_window(xi_mad14_best, xi_gl_diss): gl16_feas["diss_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_gl_diss): gl16_feas["diss_min"] += 1
                if r["association"] == "PKS 2325+093":
                    pks2325_audit = {
                        "xiA_min_mad14_best": round(xi_mad14_best, 4),
                        "xiA_max_cr90_uncooled_blob": round(xi_cr_blr_90_uncooled, 4),
                        "xiA_max_cr90_gl16_blob": round(xi_gl_blob, 4),
                        "xiA_max_cr90_gl16_diss": round(xi_gl_diss, 4),
                        "xiA_max_cr90_fv_blob": round(xi_cr_blr_90, 4),
                        "xiA_max_cr90_fv_diss": round(xi_cr_blr_90_diss, 4),
                    }

                # (e) GT09 / Rodrigues smooth radial BLR dilution 1/(1 + r^3) sensitivity (reuses KN rates at zero extra cost)
                scale_gt = (1.0 / (1.0 + rr**3)) / max(u90, 1e-30)
                fz_gt_tab = scale_gt * (fz_H_arr + fz_He_arr) + fz_ir_arr
                gd_gt_tab = gdot_syn + (scale_gt * (d_H_arr + d_He_arr) + d_ir_arr) / ph.M_E_C2_ERG
                fz_gt_ss, gm_gt_ss, _, _, _, _ = _fv_avg(gd_gt_tab, fz_gt_tab)
                xi_gt_b = ph.cr_xi_over_A_max(fz_gt_ss, gm_gt_ss, G, t_dyn_blob, delta_frac=0.5)
                xi_gt_d = ph.cr_xi_over_A_max(fz_gt_ss, gm_gt_ss, G, t_dyn_diss, delta_frac=0.5)
                if math.isfinite(xi_gt_b): gt09_feas["xi_blob_fin"].append(xi_gt_b)
                if math.isfinite(xi_gt_d): gt09_feas["xi_diss_fin"].append(xi_gt_d)
                if is_feasible_window(xi_mad14_best, xi_gt_b): gt09_feas["blob_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_gt_b): gt09_feas["blob_min"] += 1
                if is_feasible_window(xi_mad14_best, xi_gt_d): gt09_feas["diss_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_gt_d): gt09_feas["diss_min"] += 1
                if r["association"] == "PKS 2325+093":
                    pks2325_audit["xiA_max_cr90_gt09_blob"] = round(xi_gt_b, 4) if math.isfinite(xi_gt_b) else None
                    pks2325_audit["xiA_max_cr90_gt09_diss"] = round(xi_gt_d, 4) if math.isfinite(xi_gt_d) else None

                # (d) Thomson-SSC cooling sensitivity (fixed-point iterate U'_syn from cooled synchrotron emission)
                Usyn_it = 0.0
                for _ in range(12):
                    _, Pbs, Pcs = ph.exact_ss_electron_distribution(
                        g_edges, gd_e_90 + c_th_cool * Usyn_it * g2m1_edges, gmin, gmax, ae, t_esc
                    )
                    g2m1_s = float(np.sum(Pbs * (g_mid_90 * g_mid_90 - 1.0)))
                    Usyn_new = 0.75 * ((4.0 / 3.0) * math.pi * (R**3) * np_e * (4.0 / 3.0) * ph.SIGMA_T * ph.C_LIGHT * Up_B * g2m1_s) / (4.0 * math.pi * R * R * ph.C_LIGHT)
                    if abs(Usyn_new - Usyn_it) <= 1e-4 * max(Up_B + Up_ext, 1e-30):
                        Usyn_it = Usyn_new
                        break
                    Usyn_it = 0.5 * Usyn_it + 0.5 * Usyn_new
                fz90_mid_s = np.interp(np.log(g_mid_90), ln_g_tab, fz90_tot_tab / g2_tab) * (g_mid_90 * g_mid_90)
                fz_ssc = float(np.sum(Pbs * fz90_mid_s) + Pcs * fz90_tot_tab[0])
                gm_ssc = float(np.sum(Pbs * g_mid_90) + Pcs * g_floor)
                xi_ssc_b = ph.cr_xi_over_A_max(fz_ssc, gm_ssc, G, t_dyn_blob, delta_frac=0.5)
                xi_ssc_d = ph.cr_xi_over_A_max(fz_ssc, gm_ssc, G, t_dyn_diss, delta_frac=0.5)
                if is_feasible_window(xi_mad14_best, xi_ssc_b): ssc_feas["blob_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_ssc_b): ssc_feas["blob_min"] += 1
                if is_feasible_window(xi_mad14_best, xi_ssc_d): ssc_feas["diss_best"] += 1
                if is_feasible_window(xi_mad14_min, xi_ssc_d): ssc_feas["diss_min"] += 1

        out.append({
            "cgrabs_name": r["cgrabs_name"], "association": r["association"],
            "blazar_class": cls, "z": z, "B_G": B, "Gamma": G,
            "R_diss_over_R_BLR": (Rdiss / Rblr) if (Rblr > 0 and Rdiss > 0) else math.nan,
            "gamma_e_min": gmin, "g_mean": g_mean, "g_mean_ss_kn": g_mean_ss_kn,
            "fz_ss_over_fz_inj": fz_ss_over_inj, "f_cool": f_cool,
            "log10_L_disk": math.log10(max(Ld, 1e-30)),
            "log10_L_edd": math.log10(Ledd),
            "log10_Pp0_2s": math.log10(Pp0),
            "log10_PB_k53_2s": math.log10(PB_k53),
            "log10_Pe_ss_2s": math.log10(Pe_ss),
            "log10_Pr_lat_2s": math.log10(Pr_lat_2s),
            "log10_Pp_rel_best_2s": math.log10(Pp_rel_best) if Pp_rel_best > 0 else math.nan,
            "log10_Pp_rel_min_2s": math.log10(Pp_rel_min) if Pp_rel_min > 0 else math.nan,
            # PRIMARY lepto-hadronic bounds (best fit & 1-sigma minimum)
            "xiA_min_mad14_best": xi_mad14_best, "st_mad14_best": st_mad14_best,
            "xiA_min_mad14_g1_best": xi_mad14_g1_best, "st_mad14_g1_best": st_mad14_g1_best,
            "xiA_min_mad5_best": xi_mad5_best, "xiA_min_mad30_best": xi_mad30_best,
            "xiA_min_edd_best": xi_edd_best, "st_edd_best": st_edd_best,
            "xiA_min_mad14_min": xi_mad14_min, "st_mad14_min": st_mad14_min,
            "xiA_min_mad14_g1_min": xi_mad14_g1_min, "st_mad14_g1_min": st_mad14_g1_min,
            "xiA_min_mad5_min": xi_mad5_min, "xiA_min_mad30_min": xi_mad30_min,
            "xiA_min_edd_min": xi_edd_min, "st_edd_min": st_edd_min,
            # COMPARISON leptonic-only baseline (Lp_p_inj omitted)
            "xiA_min_mad14_lep0": xi_mad14_lep0, "st_mad14_lep0": st_mad14_lep0,
            "xiA_min_mad14_g1_lep0": xi_mad14_g1_lep0,
            "xiA_min_mad5_lep0": xi_mad5_lep0, "xiA_min_mad30_lep0": xi_mad30_lep0,
            "xiA_min_edd_lep0": xi_edd_lep0, "st_edd_lep0": st_edd_lep0,
            # PRIMARY cooled steady-state KN Compton-rocket upper bounds (t_dyn_blob & t_dyn_diss)
            "xiA_max_cr_blr90_H": xi_cr_blr_90_H,
            "xiA_max_cr_blr90": xi_cr_blr_90,
            "xiA_max_cr_blr90_mag": xi_cr_blr_90_mag,
            "xiA_max_cr_blr90_prel_best": xi_cr_blr_90_prel_best,
            "xiA_max_cr_blr90_prel_min": xi_cr_blr_90_prel_min,
            "xiA_max_cr_blr90_mag_prel_best": xi_cr_blr_90_mag_prel_best,
            "xiA_max_cr_blr90_mag_prel_min": xi_cr_blr_90_mag_prel_min,
            "xiA_max_cr_blr30": xi_cr_blr_30,
            "xiA_max_cr_blr30_prel_best": xi_cr_blr_30_prel_best,
            "xiA_max_cr_blr30_prel_min": xi_cr_blr_30_prel_min,
            "xiA_max_cr_blr90_diss": xi_cr_blr_90_diss,
            "xiA_max_cr_blr90_diss_mag": xi_cr_blr_90_diss_mag,
            "xiA_max_cr_blr90_diss_prel_best": xi_cr_blr_90_diss_prel_best,
            "xiA_max_cr_blr90_diss_prel_min": xi_cr_blr_90_diss_prel_min,
            "xiA_max_cr_blr90_diss_mag_prel_best": xi_cr_blr_90_diss_mag_prel_best,
            "xiA_max_cr_blr90_diss_mag_prel_min": xi_cr_blr_90_diss_mag_prel_min,
            "xiA_max_cr_blr30_diss": xi_cr_blr_30_diss,
            "xiA_max_cr_blr30_diss_prel_best": xi_cr_blr_30_diss_prel_best,
            "xiA_max_cr_blr30_diss_prel_min": xi_cr_blr_30_diss_prel_min,
            "xiA_max_cr_ir": xi_cr_ir,
            # Uncooled injected comparison (overstates drag; non-physical for Rodrigues cooled steady-state fits)
            "xiA_max_cr_blr90_uncooled": xi_cr_blr_90_uncooled,
            "xiA_max_cr_blr90_diss_uncooled": xi_cr_blr_90_diss_uncooled,
            "xiA_max_tav_e1": xi_tav_e1, "xiA_max_tav_e01_hyb": xi_tav_e01_hyb,
            "xi_max_had_best": xi_had_max_best,
            "xi_max_had_1sig": xi_had_max_1sig,
        })

    out_csv = os.path.join(OUT_DIR, "rodrigues2024_per_source_bounds.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    # Stratified summary across all classes & proton-power modes (all windows strictly require finite xi_min!)
    summary = {}
    for label, pred in [
        ("ALL_324", lambda x: True),
        ("FSRQ_241", lambda x: x["blazar_class"] == "FSRQ"),
        ("BLLac_77", lambda x: x["blazar_class"] in ("LBL", "IBL", "HBL")),
        ("LBL_38", lambda x: x["blazar_class"] == "LBL"),
        ("IBL_22", lambda x: x["blazar_class"] == "IBL"),
        ("HBL_17", lambda x: x["blazar_class"] == "HBL"),
        ("NonLep_62", lambda x: math.isfinite(x["xi_max_had_1sig"])),
        ("HadBest_106", lambda x: math.isfinite(x["xi_max_had_best"])),
        ("PureLep_218", lambda x: not math.isfinite(x["xi_max_had_best"])),
    ]:
        sub = [x for x in out if pred(x)]
        def st_dict(col):
            vals = [x[col] for x in sub if math.isfinite(x[col])]
            n_inf = sum(1 for x in sub if math.isinf(x[col]))
            if not vals:
                return {"n_fin": 0, "n_inf": n_inf}
            q16, q50, q84 = np.percentile(vals, [16, 50, 84])
            return {"n_fin": len(vals), "n_inf": n_inf, "med": float(q50), "p16": float(q16), "p84": float(q84)}

        def mode_block(suffix, cr_prel_col, cr_mag_prel_col, cr30_prel_col, cr_diss_prel_col, cr_diss_mp_col, cr30_diss_prel_col, had_cap_col):
            lo_m = f"xiA_min_mad14_{suffix}"
            st_m = f"st_mad14_{suffix}"
            lo_e = f"xiA_min_edd_{suffix}"
            st_e = f"st_edd_{suffix}"
            return {
                "xiA_min_mad14": st_dict(lo_m),
                "xiA_min_mad14_g1": st_dict(f"xiA_min_mad14_g1_{suffix}"),
                "xiA_min_mad5": st_dict(f"xiA_min_mad5_{suffix}"),
                "xiA_min_mad30": st_dict(f"xiA_min_mad30_{suffix}"),
                "xiA_min_edd": st_dict(lo_e),
                "n_bound_mad14": sum(1 for x in sub if x[st_m] == "bound"),
                "n_uncon_mad14": sum(1 for x in sub if x[st_m] == "unconstrained"),
                "n_infeas_mad14": sum(1 for x in sub if x[st_m] == "infeasible"),
                "n_bound_edd": sum(1 for x in sub if x[st_e] == "bound"),
                "n_uncon_edd": sum(1 for x in sub if x[st_e] == "unconstrained"),
                "n_infeas_edd": sum(1 for x in sub if x[st_e] == "infeasible"),
                # Cooled steady-state CR windows under t_dyn_blob = Gamma * R_blob / c
                "n_feas_mad14_cr90_H": sum(1 for x in sub if is_feasible_window(x[lo_m], x["xiA_max_cr_blr90_H"])),
                "n_feas_mad14_cr90": sum(1 for x in sub if is_feasible_window(x[lo_m], x["xiA_max_cr_blr90"])),
                "n_feas_mad14_cr90_mag": sum(1 for x in sub if is_feasible_window(x[lo_m], x["xiA_max_cr_blr90_mag"])),
                "n_feas_mad14_cr90_prel": sum(1 for x in sub if is_feasible_window(x[lo_m], x[cr_prel_col])),
                "n_feas_mad14_cr90_mag_prel": sum(1 for x in sub if is_feasible_window(x[lo_m], x[cr_mag_prel_col])),
                "n_feas_mad14_cr30": sum(1 for x in sub if is_feasible_window(x[lo_m], x["xiA_max_cr_blr30"])),
                "n_feas_mad14_cr30_prel": sum(1 for x in sub if is_feasible_window(x[lo_m], x[cr30_prel_col])),
                # Cooled steady-state CR windows under t_dyn_diss = R_diss / (beta * c)
                "n_feas_mad14_cr90_diss": sum(1 for x in sub if is_feasible_window(x[lo_m], x["xiA_max_cr_blr90_diss"])),
                "n_feas_mad14_cr90_diss_mag": sum(1 for x in sub if is_feasible_window(x[lo_m], x["xiA_max_cr_blr90_diss_mag"])),
                "n_feas_mad14_cr90_diss_prel": sum(1 for x in sub if is_feasible_window(x[lo_m], x[cr_diss_prel_col])),
                "n_feas_mad14_cr90_diss_mag_prel": sum(1 for x in sub if is_feasible_window(x[lo_m], x[cr_diss_mp_col])),
                "n_feas_mad14_cr30_diss": sum(1 for x in sub if is_feasible_window(x[lo_m], x["xiA_max_cr_blr30_diss"])),
                "n_feas_mad14_cr30_diss_prel": sum(1 for x in sub if is_feasible_window(x[lo_m], x[cr30_diss_prel_col])),
                # Eddington cooled steady-state CR windows (both dynamical times)
                "n_feas_edd_cr90": sum(1 for x in sub if is_feasible_window(x[lo_e], x["xiA_max_cr_blr90"])),
                "n_feas_edd_cr90_prel": sum(1 for x in sub if is_feasible_window(x[lo_e], x[cr_prel_col])),
                "n_feas_edd_cr30": sum(1 for x in sub if is_feasible_window(x[lo_e], x["xiA_max_cr_blr30"])),
                "n_feas_edd_cr90_diss": sum(1 for x in sub if is_feasible_window(x[lo_e], x["xiA_max_cr_blr90_diss"])),
                "n_feas_edd_cr90_diss_prel": sum(1 for x in sub if is_feasible_window(x[lo_e], x[cr_diss_prel_col])),
                "n_feas_edd_cr30_diss": sum(1 for x in sub if is_feasible_window(x[lo_e], x["xiA_max_cr_blr30_diss"])),
                "n_feas_mad14_tav1": sum(1 for x in sub if is_feasible_window(x[lo_m], x["xiA_max_tav_e1"])),
                "n_feas_mad14_had": sum(1 for x in sub if is_feasible_window(x[lo_m], x[had_cap_col])),
            }

        s = {
            "N": len(sub),
            "best_fit_Lp": mode_block("best", "xiA_max_cr_blr90_prel_best", "xiA_max_cr_blr90_mag_prel_best", "xiA_max_cr_blr30_prel_best", "xiA_max_cr_blr90_diss_prel_best", "xiA_max_cr_blr90_diss_mag_prel_best", "xiA_max_cr_blr30_diss_prel_best", "xi_max_had_best"),
            "min_1sig_Lp": mode_block("min", "xiA_max_cr_blr90_prel_min", "xiA_max_cr_blr90_mag_prel_min", "xiA_max_cr_blr30_prel_min", "xiA_max_cr_blr90_diss_prel_min", "xiA_max_cr_blr90_diss_mag_prel_min", "xiA_max_cr_blr30_diss_prel_min", "xi_max_had_1sig"),
            "lep0_comparison": mode_block("lep0", "xiA_max_cr_blr90", "xiA_max_cr_blr90_mag", "xiA_max_cr_blr30", "xiA_max_cr_blr90_diss", "xiA_max_cr_blr90_diss_mag", "xiA_max_cr_blr30_diss", "xi_max_had_1sig"),
            "xiA_max_cr_blr90_H": st_dict("xiA_max_cr_blr90_H"),
            "xiA_max_cr_blr90": st_dict("xiA_max_cr_blr90"),
            "xiA_max_cr_blr90_mag": st_dict("xiA_max_cr_blr90_mag"),
            "xiA_max_cr_blr90_prel_best": st_dict("xiA_max_cr_blr90_prel_best"),
            "xiA_max_cr_blr90_prel_min": st_dict("xiA_max_cr_blr90_prel_min"),
            "xiA_max_cr_blr90_mag_prel_best": st_dict("xiA_max_cr_blr90_mag_prel_best"),
            "xiA_max_cr_blr90_mag_prel_min": st_dict("xiA_max_cr_blr90_mag_prel_min"),
            "xiA_max_cr_blr30": st_dict("xiA_max_cr_blr30"),
            "xiA_max_cr_blr90_diss": st_dict("xiA_max_cr_blr90_diss"),
            "xiA_max_cr_blr90_diss_mag": st_dict("xiA_max_cr_blr90_diss_mag"),
            "xiA_max_cr_blr90_diss_prel_best": st_dict("xiA_max_cr_blr90_diss_prel_best"),
            "xiA_max_cr_blr90_diss_prel_min": st_dict("xiA_max_cr_blr90_diss_prel_min"),
            "xiA_max_cr_blr30_diss": st_dict("xiA_max_cr_blr30_diss"),
            "xiA_max_cr_ir": st_dict("xiA_max_cr_ir"),
            "xiA_max_tav_e1": st_dict("xiA_max_tav_e1"),
            "xi_max_had_best": st_dict("xi_max_had_best"),
            "xi_max_had_1sig": st_dict("xi_max_had_1sig"),
        }
        summary[label] = s
        b = s["best_fit_Lp"]
        mn = s["min_1sig_Lp"]
        lp0 = s["lep0_comparison"]
        print(
            f"  {label:11s} (N={s['N']:3d}): "
            f"BEST MAD14[{b['n_bound_mad14']:2d}/{b['n_uncon_mad14']:3d}/{b['n_infeas_mad14']:2d}] Edd_inf={b['n_infeas_edd']:2d} CR90_blob={b['n_feas_mad14_cr90']:3d}(+p:{b['n_feas_mad14_cr90_prel']:3d}) diss={b['n_feas_mad14_cr90_diss']:3d}(+mp:{b['n_feas_mad14_cr90_diss_mag_prel']:3d},30:{b['n_feas_mad14_cr30_diss']:3d}) | "
            f"MIN MAD14[{mn['n_bound_mad14']:2d}/{mn['n_uncon_mad14']:3d}/{mn['n_infeas_mad14']:2d}] Edd_inf={mn['n_infeas_edd']:2d} CR90_blob={mn['n_feas_mad14_cr90']:3d}(+p:{mn['n_feas_mad14_cr90_prel']:3d}) diss={mn['n_feas_mad14_cr90_diss']:3d}(+mp:{mn['n_feas_mad14_cr90_diss_mag_prel']:3d},30:{mn['n_feas_mad14_cr30_diss']:3d})"
        )

    # Notable sources
    print("  --- Notable sources (Rodrigues 2024, lepto-hadronic, cooled SS CR90) ---")
    for x in out:
        if x["association"] in ("3C 279", "S4 0954+65", "Mkn 421", "AP Librae", "PKS 2325+093", "PKS 1329-049", "PKS 0347-211", "PKS 2227-08"):
            print(f"    {x['association']:14s} ({x['blazar_class']:4s}) r/R_BLR={x['R_diss_over_R_BLR']:4.2f}: MAD14(best/min)={x['xiA_min_mad14_best']:6.2f}/{x['xiA_min_mad14_min']:6.2f}, CR90_blob={x['xiA_max_cr_blr90']:7.2f}, CR90_diss={x['xiA_max_cr_blr90_diss']:7.2f} (uncooled:{x['xiA_max_cr_blr90_uncooled']:6.2f}), Tav1<={x['xiA_max_tav_e1']:5.1f}")

    rr_a = np.array(r_blr_ratios)
    td_a = np.array(tdyn_ratios)
    tp_a = np.array(t_psyn_over_tesc)
    tpg_b = np.array(t_pg_blr_over_tesc)
    tpg_s = np.array(t_pg_syn_over_tesc)
    tbh_e = np.array(t_bh_ext_over_tesc)
    fss_a = np.array(fss_over_fpulse)

    # Monte Carlo systematic uncertainty propagation on Rodrigues 2024 counts (N_mc = 10,000):
    # obs-scatter: sigma(log10 L_disk)=0.30 dex, sigma(log10 M_BH)=0.40 dex, kappa_B in [4/3, 2]
    # full-prior: also varies eta_MAD/eps_d log-uniformly in [5, 30] and g_geom uniformly in [1.0, 1.5]
    rng_rod = np.random.default_rng(20261227)
    N_mc_rod = 10000
    rod_mc_unc = {"N_mc": N_mc_rod}
    for grp_k, pred_fn in [
        ("FSRQ_241", lambda x: x["blazar_class"] == "FSRQ"),
        ("BLLac_77", lambda x: x["blazar_class"] in ("LBL", "IBL", "HBL")),
        ("ALL_324", lambda x: True),
    ]:
        sub_m = [x for x in out if pred_fn(x)]
        Ns = len(sub_m)
        PB_k1_a = np.array([(10.0 ** x["log10_PB_k53_2s"]) * (3.0 / 5.0) for x in sub_m])
        Pe_a = np.array([10.0 ** x["log10_Pe_ss_2s"] for x in sub_m])
        Pr_a = np.array([10.0 ** x["log10_Pr_lat_2s"] for x in sub_m])
        Pp0_a = np.array([10.0 ** x["log10_Pp0_2s"] for x in sub_m])
        Ppb_a = np.array([0.0 if math.isnan(x["log10_Pp_rel_best_2s"]) else (10.0 ** x["log10_Pp_rel_best_2s"]) for x in sub_m])
        Ppm_a = np.array([0.0 if math.isnan(x["log10_Pp_rel_min_2s"]) else (10.0 ** x["log10_Pp_rel_min_2s"]) for x in sub_m])
        Ld_a = np.array([10.0 ** x["log10_L_disk"] for x in sub_m])
        Ledd_a = np.array([10.0 ** x["log10_L_edd"] for x in sub_m])
        cr90_blob_a = np.array([x["xiA_max_cr_blr90"] for x in sub_m])
        cr90_diss_a = np.array([x["xiA_max_cr_blr90_diss"] for x in sub_m])

        dlogLd = rng_rod.normal(0.0, 0.30, size=(N_mc_rod, Ns))
        dlogMbh = rng_rod.normal(0.0, 0.40, size=(N_mc_rod, Ns))
        kB_mc = rng_rod.uniform(4.0 / 3.0, 2.0, size=(N_mc_rod, 1))
        eta_mc = 10.0 ** rng_rod.uniform(math.log10(5.0), math.log10(30.0), size=(N_mc_rod, 1))
        g_mc = rng_rod.uniform(1.0 / 1.5, 1.0, size=(N_mc_rod, 1))
        cap_m14_obs = 14.0 * Ld_a[None, :] * (10.0 ** dlogLd)
        cap_m_full = eta_mc * Ld_a[None, :] * (10.0 ** dlogLd)
        cap_e_obs = Ledd_a[None, :] * (10.0 ** dlogMbh)

        def _q3(arr):
            q16, q50, q84 = np.percentile(arr, [16, 50, 84])
            return {"q50": float(q50), "q16": float(q16), "q84": float(q84)}

        rod_mc_unc[grp_k] = {}
        for m_k, Ppr_a in (("best", Ppb_a), ("min", Ppm_a)):
            Pnc_o = kB_mc * PB_k1_a[None, :] + Pe_a[None, :] + Pr_a[None, :] + Ppr_a[None, :]
            rem_o = cap_m14_obs - Pnc_o
            xi_o = np.where(rem_o <= 0.0, np.inf, np.maximum(1.0, Pp0_a[None, :] / np.maximum(rem_o, 1e-30)))
            Pnc_f = kB_mc * PB_k1_a[None, :] + g_mc * (Pe_a[None, :] + Ppr_a[None, :]) + Pr_a[None, :]
            rem_f = cap_m_full - Pnc_f
            xi_f = np.where(rem_f <= 0.0, np.inf, np.maximum(1.0, g_mc * Pp0_a[None, :] / np.maximum(rem_f, 1e-30)))
            rod_mc_unc[grp_k][m_k] = {
                "obs_scatter": {
                    "mad14_infeas": _q3(np.sum(Pnc_o >= cap_m14_obs, axis=1)),
                    "edd_infeas": _q3(np.sum(Pnc_o >= cap_e_obs, axis=1)),
                    "cr90_blob_windows": _q3(np.sum(np.isfinite(xi_o) & (xi_o <= cr90_blob_a[None, :]), axis=1)),
                    "cr90_diss_windows": _q3(np.sum(np.isfinite(xi_o) & (xi_o <= cr90_diss_a[None, :]), axis=1)),
                },
                "full_prior": {
                    "mad_infeas": _q3(np.sum(Pnc_f >= cap_m_full, axis=1)),
                    "edd_infeas": _q3(np.sum(Pnc_f >= cap_e_obs, axis=1)),
                    "cr90_blob_windows": _q3(np.sum(np.isfinite(xi_f) & (xi_f <= cr90_blob_a[None, :]), axis=1)),
                    "cr90_diss_windows": _q3(np.sum(np.isfinite(xi_f) & (xi_f <= cr90_diss_a[None, :]), axis=1)),
                },
            }

    # Finite-volume cooling solver grid-convergence verification on 3 benchmark FSRQs
    fv_conv_rows = []
    rows_by_assoc = {r["association"]: r for r in rows}
    for cname in ("PKS 2325+093", "PKS 0347-211", "PMN J0625-5438"):
        rc = rows_by_assoc[cname]
        Rc, Bc, Gc = rc["R_blob_cm"], rc["B_G"], rc["Gamma"]
        bc = math.sqrt(1.0 - 1.0 / (Gc * Gc))
        gmin_c, gmax_c, ae_c = rc["gamma_e_min"], rc["gamma_e_max"], rc["alpha_e"]
        Ldc, Rblrc, Rdissc = rc["L_disk_cgs"], rc["R_BLR_cm"], rc["R_diss_cm"]
        tesc_c = Rc / ph.C_LIGHT
        UpB_c = Bc * Bc / (8.0 * math.pi)
        Ublr0_c = 0.1 * Ldc / (4.0 * math.pi * ph.C_LIGHT * Rblrc * Rblrc)
        Rtor_c = 2.5e18 * math.sqrt(max(Ldc, 1e35) / 1.0e45)
        Utor_c = 0.5 * Ldc / (4.0 * math.pi * ph.C_LIGHT * Rtor_c * Rtor_c)
        rrc = Rdissc / Rblrc
        td_b_c = Gc * tesc_c
        td_d_c = Rdissc / (bc * ph.C_LIGHT)
        m90_c, w90_c, u90_c = ph.blr_angle_distribution(32, r_ratio=rrc, theta_blr_deg=90.0)
        entry = {"source": cname, "levels": []}
        for lbl_c, (n_lo_c, n_g_c, M_lo_c, M_hi_c, n_a_c, gfl_c) in [
            ("coarse", (12, 24, 40, 80, 12, 1.001)),
            ("prod", (16, 32, 60, 120, 16, 1.001)),
            ("ref", (24, 48, 120, 240, 24, 1.0001)),
        ]:
            gt_c = np.concatenate([np.geomspace(gfl_c, gmin_c, n_lo_c, endpoint=False), np.geomspace(gmin_c, gmax_c, n_g_c)])
            fh_c, dh_c = ph.comoving_kn_rates_batch(gt_c, Gc, 10.2, Ublr0_c * u90_c, m90_c, w90_c, n_a_c, n_a_c)
            fhe_c, dhe_c = ph.comoving_kn_rates_batch(gt_c, Gc, 40.8, 0.5 * Ublr0_c * u90_c, m90_c, w90_c, n_a_c, n_a_c)
            fir_c, dir_c = ph.comoving_kn_rates_batch(gt_c, Gc, 0.3, Utor_c, mu_iso, w_iso, n_a_c, n_a_c)
            fz_c = fh_c + fhe_c + fir_c
            gd_c = c_th_cool * UpB_c * (gt_c * gt_c - 1.0) + (dh_c + dhe_c + dir_c) / ph.M_E_C2_ERG
            ge_c = np.concatenate([np.geomspace(gfl_c, gmin_c, M_lo_c, endpoint=False), np.geomspace(gmin_c, gmax_c, M_hi_c)])
            gde_c = np.interp(np.log(ge_c), np.log(gt_c), gd_c / np.maximum(gt_c * gt_c - 1.0, 1e-12)) * (ge_c * ge_c - 1.0)
            gmid_c, Pb_c, Pc_c = ph.exact_ss_electron_distribution(ge_c, gde_c, gmin_c, gmax_c, ae_c, tesc_c)
            fz_mid_c = np.interp(np.log(gmid_c), np.log(gt_c), fz_c / (gt_c * gt_c)) * (gmid_c * gmid_c)
            fz_avg_c = float(np.sum(Pb_c * fz_mid_c) + Pc_c * fz_c[0])
            gm_avg_c = float(np.sum(Pb_c * gmid_c) + Pc_c * gfl_c)
            entry["levels"].append({
                "level": lbl_c, "grid": [n_lo_c, n_g_c, M_lo_c, M_hi_c, n_a_c, gfl_c],
                "gm_ss": round(gm_avg_c, 4), "fz_ss": fz_avg_c,
                "xi_blob": round(ph.cr_xi_over_A_max(fz_avg_c, gm_avg_c, Gc, td_b_c, delta_frac=0.5), 4),
                "xi_diss": round(ph.cr_xi_over_A_max(fz_avg_c, gm_avg_c, Gc, td_d_c, delta_frac=0.5), 4),
            })
        fv_conv_rows.append(entry)

    # Stiffness-free nonlinear Compton-rocket deceleration ODE audit (exact GL9 fixed-r halving
    # & adaptive step-controlled RK2 outward radial propagation r(t) over t_dyn_diss; 0 flips at 2x finer tol)
    u_gl9, w_gl9 = np.polynomial.legendre.leggauss(9)
    mu_iso16, w_iso16, _ = ph.blr_angle_distribution(16, r_ratio=0.0, theta_blr_deg=90.0)

    def _cooled_fz_gm_ode(G_v, rr_v, R_v, B_v, gmin_v, gmax_v, ae_v, Ublr0_v, Utor_v):
        tesc_v = R_v / ph.C_LIGHT
        UpB_v = B_v * B_v / (8.0 * math.pi)
        m90_v, w90_v, u90_v = ph.blr_angle_distribution(24, r_ratio=rr_v, theta_blr_deg=90.0)
        gfl_v = 1.001
        gt_v = np.concatenate([np.geomspace(gfl_v, gmin_v, 12, endpoint=False), np.geomspace(gmin_v, gmax_v, 24)]) if gmin_v > 1.02 else np.geomspace(gmin_v, gmax_v, 24)
        ge_v = np.concatenate([np.geomspace(gfl_v, gmin_v, 48, endpoint=False), np.geomspace(gmin_v, gmax_v, 96)]) if gmin_v > 1.02 else np.geomspace(gmin_v, gmax_v, 96)
        g2_v = gt_v * gt_v
        g2m1_v = np.maximum(g2_v - 1.0, 1e-12)
        lng_v, lnge_v, g2m1e_v = np.log(gt_v), np.log(ge_v), ge_v * ge_v - 1.0
        fh_v, dh_v = ph.comoving_kn_rates_batch(gt_v, G_v, 10.2, Ublr0_v * u90_v, m90_v, w90_v, 12, 12)
        fhe_v, dhe_v = ph.comoving_kn_rates_batch(gt_v, G_v, 40.8, 0.5 * Ublr0_v * u90_v, m90_v, w90_v, 12, 12)
        fir_v, dir_v = ph.comoving_kn_rates_batch(gt_v, G_v, 0.3, Utor_v, mu_iso16, w_iso16, 12, 12)
        fz_t = fh_v + fhe_v + fir_v
        gd_t = c_th_cool * UpB_v * (g2_v - 1.0) + (dh_v + dhe_v + dir_v) / ph.M_E_C2_ERG
        gde_v = np.interp(lnge_v, lng_v, gd_t / g2m1_v) * g2m1e_v
        gmid_v, Pb_v, Pc_v = ph.exact_ss_electron_distribution(ge_v, gde_v, gmin_v, gmax_v, ae_v, tesc_v)
        fz_avg_v = float(np.sum(Pb_v * np.interp(np.log(gmid_v), lng_v, fz_t / g2_v) * (gmid_v * gmid_v)) + Pc_v * fz_t[0])
        gm_avg_v = float(np.sum(Pb_v * gmid_v) + Pc_v * gfl_v)
        return fz_avg_v, gm_avg_v

    def _exact_const_r_nl_ximax(rc_o, td_o):
        G0_o = rc_o["Gamma"]
        Ld_o, Rblr_o, Rdiss_o = rc_o["L_disk_cgs"], rc_o["R_BLR_cm"], rc_o["R_diss_cm"]
        Ublr0_o = 0.1 * Ld_o / (4.0 * math.pi * ph.C_LIGHT * Rblr_o * Rblr_o)
        Rtor_o = 2.5e18 * math.sqrt(max(Ld_o, 1e35) / 1.0e45)
        Utor_o = 0.5 * Ld_o / (4.0 * math.pi * ph.C_LIGHT * Rtor_o * Rtor_o)
        rr0_o = Rdiss_o / Rblr_o
        Glo_o = max(1.05, 0.5 * G0_o)
        G_pts = 0.5 * (G0_o - Glo_o) * u_gl9 + 0.5 * (G0_o + Glo_o)
        G_wts = 0.5 * (G0_o - Glo_o) * w_gl9
        Ip_o, Ie_o = 0.0, 0.0
        for Gv, wv in zip(G_pts, G_wts):
            fzv, gmv = _cooled_fz_gm_ode(float(Gv), rr0_o, rc_o["R_blob_cm"], rc_o["B_G"], rc_o["gamma_e_min"], rc_o["gamma_e_max"], rc_o["alpha_e"], Ublr0_o, Utor_o)
            if fzv >= 0.0:
                return math.inf
            bv = math.sqrt(1.0 - 1.0 / (Gv * Gv))
            den = bv * ph.C_LIGHT * abs(fzv)
            Ip_o += wv / den
            Ie_o += wv * ((4.0 / 3.0) * gmv * ph.M_E_C2_ERG) / den
        if Ie_o >= td_o:
            return math.inf
        return (ph.M_P_C2_ERG * Ip_o) / (td_o - Ie_o)

    def _adaptive_prop_r_feasible(rc_o, xi_val, td_o, max_dG_frac=0.06, max_dr_frac=0.15):
        G0_o = rc_o["Gamma"]
        Ld_o, Rblr_o, Rdiss_o = rc_o["L_disk_cgs"], rc_o["R_BLR_cm"], rc_o["R_diss_cm"]
        Ublr0_o = 0.1 * Ld_o / (4.0 * math.pi * ph.C_LIGHT * Rblr_o * Rblr_o)
        Rtor_o = 2.5e18 * math.sqrt(max(Ld_o, 1e35) / 1.0e45)
        Utor_o = 0.5 * Ld_o / (4.0 * math.pi * ph.C_LIGHT * Rtor_o * Rtor_o)
        G_c, rr_c, t_c = G0_o, Rdiss_o / Rblr_o, 0.0
        G_stop = max(1.05, 0.5 * G0_o)
        inv_xi = (1.0 / xi_val) if math.isfinite(xi_val) else 0.0
        while t_c < td_o - 1e-12 * td_o:
            if G_c <= G_stop:
                return False
            b_c = math.sqrt(1.0 - 1.0 / (G_c * G_c))
            fz1, gm1 = _cooled_fz_gm_ode(G_c, rr_c, rc_o["R_blob_cm"], rc_o["B_G"], rc_o["gamma_e_min"], rc_o["gamma_e_max"], rc_o["alpha_e"], Ublr0_o, Utor_o)
            w1 = ph.M_P_C2_ERG * inv_xi + (4.0 / 3.0) * gm1 * ph.M_E_C2_ERG
            dG1 = b_c * ph.C_LIGHT * fz1 / w1
            dt_g = (max_dG_frac * G_c) / abs(dG1) if dG1 < -1e-30 else td_o
            dt_r = (max_dr_frac * rr_c * Rblr_o) / (b_c * ph.C_LIGHT)
            dt_s = min(td_o - t_c, dt_g, dt_r)
            Gm_c = G_c + 0.5 * dt_s * dG1
            if Gm_c <= 1.02:
                return False
            rrm_c = rr_c + 0.5 * dt_s * b_c * ph.C_LIGHT / Rblr_o
            bm_c = math.sqrt(1.0 - 1.0 / (Gm_c * Gm_c))
            fz2, gm2 = _cooled_fz_gm_ode(Gm_c, rrm_c, rc_o["R_blob_cm"], rc_o["B_G"], rc_o["gamma_e_min"], rc_o["gamma_e_max"], rc_o["alpha_e"], Ublr0_o, Utor_o)
            w2 = ph.M_P_C2_ERG * inv_xi + (4.0 / 3.0) * gm2 * ph.M_E_C2_ERG
            G_c = G_c + dt_s * (bm_c * ph.C_LIGHT * fz2 / w2)
            rr_c = rr_c + dt_s * bm_c * ph.C_LIGHT / Rblr_o
            t_c += dt_s
        return G_c >= G_stop

    out_by_cg = {x["cgrabs_name"]: x for x in out}
    nl_counts = {
        "blob_const_r_best": summary["FSRQ_241"]["best_fit_Lp"]["n_feas_mad14_cr90"],
        "blob_const_r_min": summary["FSRQ_241"]["min_1sig_Lp"]["n_feas_mad14_cr90"],
        "diss_const_r_best": summary["FSRQ_241"]["best_fit_Lp"]["n_feas_mad14_cr90_diss"],
        "diss_const_r_min": summary["FSRQ_241"]["min_1sig_Lp"]["n_feas_mad14_cr90_diss"],
        "diss_prop_r_best": summary["FSRQ_241"]["best_fit_Lp"]["n_feas_mad14_cr90_diss"],
        "diss_prop_r_min": summary["FSRQ_241"]["min_1sig_Lp"]["n_feas_mad14_cr90_diss"],
    }
    nl_prop_2x_tol_flips = 0
    for rc_o in rows:
        if rc_o["blazar_class"] != "FSRQ":
            continue
        bx = out_by_cg[rc_o["cgrabs_name"]]
        xib, xim = bx["xiA_min_mad14_best"], bx["xiA_min_mad14_min"]
        cb, cd = bx["xiA_max_cr_blr90"], bx["xiA_max_cr_blr90_diss"]
        G0_o = rc_o["Gamma"]
        b0_o = math.sqrt(1.0 - 1.0 / (G0_o * G0_o))
        td_b_o = G0_o * rc_o["R_blob_cm"] / ph.C_LIGHT
        td_d_o = rc_o["R_diss_cm"] / (b0_o * ph.C_LIGHT)
        if math.isfinite(xim) and xim > cb:
            xi_nl_b = _exact_const_r_nl_ximax(rc_o, td_b_o)
            if xim <= xi_nl_b:
                nl_counts["blob_const_r_min"] += 1
            if math.isfinite(xib) and xib > cb and xib <= xi_nl_b:
                nl_counts["blob_const_r_best"] += 1
        if math.isfinite(xim) and xim > cd:
            xi_nl_d = _exact_const_r_nl_ximax(rc_o, td_d_o)
            if xim <= xi_nl_d:
                nl_counts["diss_const_r_min"] += 1
            if math.isfinite(xib) and xib > cd and xib <= xi_nl_d:
                nl_counts["diss_const_r_best"] += 1
            ok_pm = _adaptive_prop_r_feasible(rc_o, xim, td_d_o)
            ok_pm_fine = _adaptive_prop_r_feasible(rc_o, xim, td_d_o, max_dG_frac=0.03, max_dr_frac=0.075)
            if ok_pm != ok_pm_fine:
                nl_prop_2x_tol_flips += 1
            if ok_pm:
                nl_counts["diss_prop_r_min"] += 1
            if math.isfinite(xib) and xib > cd:
                ok_pb = ok_pm if abs(xib - xim) < 1e-9 else _adaptive_prop_r_feasible(rc_o, xib, td_d_o)
                if ok_pb:
                    nl_counts["diss_prop_r_best"] += 1

    nl_benchmarks = []
    for bname in ("PKS 2325+093", "PKS 1329-049", "PKS B1319-093", "PMN J0625-5438", "PKS 0347-211", "3C 279"):
        rc_o = rows_by_assoc[bname]
        bx = out_by_cg[rc_o["cgrabs_name"]]
        G0_o = rc_o["Gamma"]
        b0_o = math.sqrt(1.0 - 1.0 / (G0_o * G0_o))
        td_b_o = G0_o * rc_o["R_blob_cm"] / ph.C_LIGHT
        td_d_o = rc_o["R_diss_cm"] / (b0_o * ph.C_LIGHT)
        nl_b_val = _exact_const_r_nl_ximax(rc_o, td_b_o)
        if _adaptive_prop_r_feasible(rc_o, math.inf, td_d_o):
            nl_d_val = math.inf
        else:
            lo_x, hi_x = -3.0, 5.0
            for _ in range(14):
                mid_x = 0.5 * (lo_x + hi_x)
                if _adaptive_prop_r_feasible(rc_o, 10.0 ** mid_x, td_d_o):
                    lo_x = mid_x
                else:
                    hi_x = mid_x
            nl_d_val = 10.0 ** (0.5 * (lo_x + hi_x))
        nl_benchmarks.append({
            "association": bname,
            "lin_blob": round(bx["xiA_max_cr_blr90"], 2) if math.isfinite(bx["xiA_max_cr_blr90"]) else None,
            "nl_const_r_blob": round(nl_b_val, 2) if math.isfinite(nl_b_val) else None,
            "lin_diss": round(bx["xiA_max_cr_blr90_diss"], 2) if math.isfinite(bx["xiA_max_cr_blr90_diss"]) else None,
            "nl_prop_r_diss": round(nl_d_val, 2) if math.isfinite(nl_d_val) else None,
        })
    print(f"  [NL ODE AUDIT] FSRQ feas: blob_const_r={nl_counts['blob_const_r_best']}/{nl_counts['blob_const_r_min']}, diss_const_r={nl_counts['diss_const_r_best']}/{nl_counts['diss_const_r_min']}, diss_prop_r={nl_counts['diss_prop_r_best']}/{nl_counts['diss_prop_r_min']} (2x_tol_flips={nl_prop_2x_tol_flips})")
    print(f"  [FV ECONS & LAT] rel_err med={np.median(fv_econs_errs):.2e} max={np.max(fv_econs_errs):.2e}; uncooled Lrad/Le med={np.median(uncooled_lrad_over_linj):.2f} (>{1}: {100*np.mean(np.array(uncooled_lrad_over_linj)>1):.1f}%); cooled={np.median(cooled_lrad_over_linj):.3f}, q_CD={np.median(cooled_q_cd):.2f}, L_LAT/(G^4 L_EC)={np.median(llat_over_lec_bol):.3f}")

    meta = {
        "rodrigues_mc_uncertainty": rod_mc_unc,
        "fsrq_r_over_R_BLR": {"min": float(rr_a.min()), "med": float(np.median(rr_a)), "max": float(rr_a.max()), "n_lt_1p15": int((rr_a < 1.15).sum())},
        "fsrq_tdyn_diss_over_blob": {"min": float(td_a.min()), "p16": float(np.percentile(td_a, 16)), "med": float(np.median(td_a)), "p84": float(np.percentile(td_a, 84)), "max": float(td_a.max())},
        "heII_at_r1p2_G15_ratio_to_H": float(abs(fz_he12) / abs(fz_h12)),
        "proton_syn_slow_cooling_ratio_min": float(tp_a.min()),
        "proton_syn_slow_cooling_ratio_med": float(np.median(tp_a)),
        "proton_pg_blr_above_thresh": int(len(tpg_b)),
        "proton_pg_blr_tpg_over_tesc_min": float(tpg_b.min()),
        "proton_pg_blr_tpg_over_tesc_med": float(np.median(tpg_b)),
        "proton_pg_blr_n_lt_1": int((tpg_b < 1.0).sum()),
        "proton_pg_syn_above_thresh": int(len(tpg_s)),
        "proton_pg_syn_tpg_over_tesc_min": float(tpg_s.min()),
        "proton_pg_syn_tpg_over_tesc_med": float(np.median(tpg_s)),
        "proton_bh_ext_above_thresh": int(len(tbh_e)),
        "proton_bh_ext_tbh_over_tesc_min": float(tbh_e.min()),
        "proton_bh_ext_tbh_over_tesc_med": float(np.median(tbh_e)),
        "proton_bh_ext_n_lt_1": int((tbh_e < 1.0).sum()),
        "am3_Pnu_all_over_Pp_rel_med": float(np.median(pnu_over_pp_rel)),
        "am3_Pnu_all_over_Pp_rel_p84": float(np.percentile(pnu_over_pp_rel, 84)),
        "am3_Pnu_all_over_Pp_rel_max": float(np.max(pnu_over_pp_rel)),
        "am3_3Lnumu_over_Lgam_med": float(np.median(lnu3_over_lgam)),
        "am3_3Lnumu_over_Lgam_p84": float(np.percentile(lnu3_over_lgam, 84)),
        "exact_ss_over_pulse_med": float(np.median(fss_a)),
        "exact_ss_over_pulse_p84": float(np.percentile(fss_a, 84)),
        "exact_ss_mad14_infeasible": mad14_exact_ss_inf,
        "exact_kn_ss_pe_audit": knss_pe_audit,
        "max_rel_diff_xi_tot_vs_cold_best": float(max_xi_diff_best),
        "max_rel_diff_xi_tot_vs_cold_min": float(max_xi_diff_min),
        "n_viol_had_cap_among_mad14_feas_best": n_viol_had_best,
        "n_viol_had_cap_among_mad14_feas_min": n_viol_had_min,
        "rodrigues_1s_halfG2_Lp_gt_Ledd_best": n_edd_1s_rod_best,
        "rodrigues_1s_halfG2_Lp_gt_Ledd_min": n_edd_1s_rod_min,
        "bolometric_lepton_audit": bol_audit,
        "fsrq_mad14_transitions": {"lep0_to_min": fsrq_tr_0_min, "lep0_to_best": fsrq_tr_0_best},
        "infeasibility_drivers": {
            f"{grp_k}_{cap_k}_{mk}": (lambda sub_inf, cap_fn, lp_col: {
                "n_infeas": len(sub_inf),
                "n_Pp_rel_alone": sum(1 for x in sub_inf if (0.0 if math.isnan(x[lp_col]) else 10.0 ** x[lp_col]) >= cap_fn(x)),
                "n_PB_alone": sum(1 for x in sub_inf if (10.0 ** x["log10_PB_k53_2s"]) >= cap_fn(x)),
                "n_Pe_alone": sum(1 for x in sub_inf if (10.0 ** x["log10_Pe_ss_2s"]) >= cap_fn(x)),
                "n_Pr_alone": sum(1 for x in sub_inf if (10.0 ** x["log10_Pr_lat_2s"]) >= cap_fn(x)),
                "Pp_rel_over_cap_med": float(np.median([(10.0 ** x[lp_col]) / cap_fn(x) for x in sub_inf if not math.isnan(x[lp_col]) and (10.0 ** x[lp_col]) >= cap_fn(x)])) if any(not math.isnan(x[lp_col]) and (10.0 ** x[lp_col]) >= cap_fn(x) for x in sub_inf) else None,
            })(
                [x for x in out if pred_fn(x) and x[f"st_{cap_k}_{mk}"] == "infeasible"],
                cap_fn,
                f"log10_Pp_rel_{mk}_2s",
            )
            for grp_k, pred_fn in [("fsrq", lambda x: x["blazar_class"] == "FSRQ"), ("bllac", lambda x: x["blazar_class"] in ("LBL", "IBL", "HBL"))]
            for cap_k, cap_fn in [("mad14", lambda x: 14.0 * (10.0 ** x["log10_L_disk"])), ("edd", lambda x: 10.0 ** x["log10_L_edd"])]
            for mk in ("best", "min")
        },
        "strictly_twosided_fsrqs": {
            f"{dt_k}_{mk}": [
                {
                    "association": x["association"],
                    "cgrabs_name": x["cgrabs_name"],
                    "r_over_R_BLR": round(x["R_diss_over_R_BLR"], 3),
                    "xiA_min_mad14": round(x[f"xiA_min_mad14_{mk}"], 4),
                    "xiA_max_cr90_blob": round(x["xiA_max_cr_blr90"], 4) if math.isfinite(x["xiA_max_cr_blr90"]) else None,
                    "xiA_max_cr90_diss": round(x["xiA_max_cr_blr90_diss"], 4) if math.isfinite(x["xiA_max_cr_blr90_diss"]) else None,
                    "xiA_max_tav1": round(x["xiA_max_tav_e1"], 4),
                    "xiA_max_cr90_uncooled": round(x["xiA_max_cr_blr90_uncooled"], 4) if math.isfinite(x["xiA_max_cr_blr90_uncooled"]) else None,
                }
                for x in out
                if x["blazar_class"] == "FSRQ"
                and math.isfinite(x[f"xiA_min_mad14_{mk}"])
                and x[f"xiA_min_mad14_{mk}"] > 1.0001
                and math.isfinite(x[cr_col])
                and x[f"xiA_min_mad14_{mk}"] <= x[cr_col]
            ]
            for dt_k, cr_col in (("blob", "xiA_max_cr_blr90"), ("diss", "xiA_max_cr_blr90_diss"))
            for mk in ("best", "min")
        },
        "kn_cooled_ss_cr90_primary": {
            "g_ss_over_g_inj_med": float(np.median(kn_ss_gm_ratios)),
            "g_ss_over_g_inj_p16": float(np.percentile(kn_ss_gm_ratios, 16)),
            "g_ss_over_g_inj_p84": float(np.percentile(kn_ss_gm_ratios, 84)),
            "fz_ss_over_fz_inj_med": float(np.median(kn_ss_fz_ratios)),
            "fz_ss_over_fz_inj_p16": float(np.percentile(kn_ss_fz_ratios, 16)),
            "fz_ss_over_fz_inj_p84": float(np.percentile(kn_ss_fz_ratios, 84)),
            "ssc_cooling_sensitivity_feas": ssc_feas,
            "gt09_radial_profile_sensitivity": {
                "blob_best": gt09_feas["blob_best"], "blob_min": gt09_feas["blob_min"],
                "diss_best": gt09_feas["diss_best"], "diss_min": gt09_feas["diss_min"],
                "xi_blob_n_fin": len(gt09_feas["xi_blob_fin"]),
                "xi_blob_med": float(np.median(gt09_feas["xi_blob_fin"])),
                "xi_diss_n_fin": len(gt09_feas["xi_diss_fin"]),
                "xi_diss_med": float(np.median(gt09_feas["xi_diss_fin"])),
            },
            "pks2325_audit": pks2325_audit,
        },
        "cooling_solver_convergence": fv_conv_rows,
        "fv_energy_conservation_and_lat_audit": {
            "econs_rel_err_med": float(np.median(fv_econs_errs)),
            "econs_rel_err_p95": float(np.percentile(fv_econs_errs, 95)),
            "econs_rel_err_max": float(np.max(fv_econs_errs)),
            "uncooled_Lrad_over_Le_inj_p16": float(np.percentile(uncooled_lrad_over_linj, 16)),
            "uncooled_Lrad_over_Le_inj_med": float(np.median(uncooled_lrad_over_linj)),
            "uncooled_Lrad_over_Le_inj_p84": float(np.percentile(uncooled_lrad_over_linj, 84)),
            "uncooled_Lrad_over_Le_inj_gt1_frac": float(np.mean(np.array(uncooled_lrad_over_linj) > 1.0)),
            "cooled_Lrad_over_Le_inj_p16": float(np.percentile(cooled_lrad_over_linj, 16)),
            "cooled_Lrad_over_Le_inj_med": float(np.median(cooled_lrad_over_linj)),
            "cooled_Lrad_over_Le_inj_p84": float(np.percentile(cooled_lrad_over_linj, 84)),
            "cooled_compton_dom_med": float(np.median(cooled_q_cd)),
            "L_lat_over_Gamma4_L_ec_ss_p16": float(np.percentile(llat_over_lec_bol, 16)),
            "L_lat_over_Gamma4_L_ec_ss_med": float(np.median(llat_over_lec_bol)),
            "L_lat_over_Gamma4_L_ec_ss_p84": float(np.percentile(llat_over_lec_bol, 84)),
        },
        "nonlinear_ode_cr_audit": {
            "fsrq_feasible_counts": nl_counts,
            "prop_r_2x_finer_tol_flips": nl_prop_2x_tol_flips,
            "benchmarks": nl_benchmarks,
        },
        "uncooled_and_gl16_comparison": {
            "gl16_xi_blob_n_fin": len(gl16_xi_blob),
            "gl16_xi_blob_med": float(np.median(gl16_xi_blob)),
            "gl16_xi_blob_p16": float(np.percentile(gl16_xi_blob, 16)),
            "gl16_xi_blob_p84": float(np.percentile(gl16_xi_blob, 84)),
            "gl16_xi_diss_n_fin": len(gl16_xi_diss),
            "gl16_xi_diss_med": float(np.median(gl16_xi_diss)),
            "gl16_feas": gl16_feas,
            "uncooled_xi_blob_n_fin": len(uncooled_feas["xi_blob_fin"]),
            "uncooled_xi_blob_med": float(np.median(uncooled_feas["xi_blob_fin"])),
            "uncooled_xi_blob_p16": float(np.percentile(uncooled_feas["xi_blob_fin"], 16)),
            "uncooled_xi_blob_p84": float(np.percentile(uncooled_feas["xi_blob_fin"], 84)),
            "uncooled_xi_diss_n_fin": len(uncooled_feas["xi_diss_fin"]),
            "uncooled_xi_diss_med": float(np.median(uncooled_feas["xi_diss_fin"])),
            "uncooled_feas_counts": {k: v for k, v in uncooled_feas.items() if not isinstance(v, list)},
        },
        "blr_quad_convergence": blr_quad_conv,
    }
    fs_b = summary["FSRQ_241"]["best_fit_Lp"]
    fs_m = summary["FSRQ_241"]["min_1sig_Lp"]
    print(f"  [R2] FSRQ r/R_BLR: [{rr_a.min():.3f}, {rr_a.max():.3f}], med={np.median(rr_a):.3f}, n<1.15={(rr_a<1.15).sum()}/{len(rr_a)}; t_dyn_diss/t_dyn_blob: [{td_a.min():.2f}, {td_a.max():.2f}], p16={np.percentile(td_a,16):.2f}, med={np.median(td_a):.2f}, p84={np.percentile(td_a,84):.2f}")
    print(f"  [HAD AUDIT] t_psyn/t_esc: min={tp_a.min():.2e}, med={np.median(tp_a):.2e}; BLR p-gamma ({len(tpg_b)}/98): min={tpg_b.min():.2f}, med={np.median(tpg_b):.1f}, n(<1)={(tpg_b<1).sum()}; syn p-gamma ({len(tpg_s)}/106): min={tpg_s.min():.1f}")
    print(f"  [SS AUDIT] exact SS / pulse: med={np.median(fss_a):.3f}; MAD14 infeas (exact SS)={mad14_exact_ss_inf}; exact KN-SS Pe FSRQ={knss_pe_audit}; max|xi_tot-xi_cold|/xi_cold={max_xi_diff_best:.2e}/{max_xi_diff_min:.2e}; 1s 0.5*G^2*Lp>Ledd={n_edd_1s_rod_best}/{n_edd_1s_rod_min}")
    print(f"  [COOLED CR90 PRIMARY] <g>/<g>_inj={np.median(kn_ss_gm_ratios):.3f}, |fz|/|fz|_inj={np.median(kn_ss_fz_ratios):.3f} | blob feas={fs_b['n_feas_mad14_cr90']}/{fs_m['n_feas_mad14_cr90']} (med={summary['FSRQ_241']['xiA_max_cr_blr90']['med']:.2f}, n_fin={summary['FSRQ_241']['xiA_max_cr_blr90']['n_fin']}) | diss feas={fs_b['n_feas_mad14_cr90_diss']}/{fs_m['n_feas_mad14_cr90_diss']} (med={summary['FSRQ_241']['xiA_max_cr_blr90_diss']['med']:.2f}, n_fin={summary['FSRQ_241']['xiA_max_cr_blr90_diss']['n_fin']}) | SSC={ssc_feas} | GL16={gl16_feas} | PKS2325={pks2325_audit}")
    summary["_meta"] = meta
    with open(os.path.join(OUT_DIR, "rodrigues2024_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    return out, summary


def part4b_kang_rodrigues_crossmatch(kang_src, rod_out, rod_sum):
    """Independent cross-check of 23/30 Kang (2014) LSP blazars that appear in Rodrigues et al. (2024),
    evaluating Rodrigues's modern consistent lepto-hadronic SED fits against the exact same 151 MHz lobe powers.
    """
    print("\n=== PART 4B: Independent Cross-Match (23/30 Kang LSP Blazars in Rodrigues 2024) ===")
    kraw = {r["j2000_name"]: r for r in load_kang()}
    rraw = {r["cgrabs_name"]: r for r in load_rodrigues()}
    rbound = {r["cgrabs_name"]: r for r in rod_out}

    def parse_j2000(s):
        s = s.replace("CGRABS ", "").strip()
        ra_h = int(s[1:3]) + int(s[3:5]) / 60.0
        sgn = 1 if s[5] == "+" else -1
        dec_d = sgn * (int(s[6:8]) + int(s[8:10]) / 60.0)
        return ra_h * 15.0, dec_d

    xrows = []
    p_ratios = {"R_over_Rkang_z": [], "B_over_Bkang": [], "G_over_dkang": [], "PB_over_PBkang_corr": [], "Pnoncold_over_kangA": [], "Pnoncold_over_kangB": []}
    n_xm_lp_best = 0
    for kb in kang_src:
        jn = kb["j2000_name"]
        kr = kraw[jn]
        match_note = "exact_coord_z"
        if jn == "J0334-4008":
            rr = rraw["CGRABS J0334-4008"]
            match_note = "z_updated_1.445_to_1.360"
        elif jn == "J1058-0133":
            rr = rraw["CGRABS J1058+0133"]
            match_note = "kang_table1_dec_sign_typo_J1058-0133_vs_+0133"
        else:
            ra1, dec1 = parse_j2000(jn)
            rr = min(
                rraw.values(),
                key=lambda x: math.hypot((ra1 - x["ra_deg"]) * math.cos(math.radians(0.5 * (dec1 + x["dec_deg"]))), dec1 - x["dec_deg"]),
            )
            sep = math.hypot((ra1 - rr["ra_deg"]) * math.cos(math.radians(0.5 * (dec1 + rr["dec_deg"]))), dec1 - rr["dec_deg"])
            if not (sep < 0.35 and abs(kr["z"] - rr["z"]) < 0.05):
                continue

        rb = rbound[rr["cgrabs_name"]]
        Q_gs13 = 10.0 ** kb["log10_Q_gs13"]
        Q_w10 = 10.0 ** kb["log10_Q_w10"]
        Q_in = 10.0 ** kb["log10_Q_in_ic"]
        PB_k53 = 10.0 ** rb["log10_PB_k53_2s"]
        PB_k1 = PB_k53 * (3.0 / 5.0)
        Pe_r = 10.0 ** rb["log10_Pe_ss_2s"]
        Pp0_r = 10.0 ** rb["log10_Pp0_2s"]
        Ppb_r = 0.0 if math.isnan(rb["log10_Pp_rel_best_2s"]) else (10.0 ** rb["log10_Pp_rel_best_2s"])
        Ppm_r = 0.0 if math.isnan(rb["log10_Pp_rel_min_2s"]) else (10.0 ** rb["log10_Pp_rel_min_2s"])
        if Ppb_r > 0.0:
            n_xm_lp_best += 1
        zk = kr["z"]; Bk = kr["B_G"]; dk = kr["delta"]
        PB_k_pub_2s = 2.0 * (10.0 ** kr["log10_PB_1s"])
        Pe_k_pub_2s = 2.0 * (10.0 ** kr["log10_Pe_1s"])
        R_k_z = math.sqrt((10.0 ** kr["log10_PB_1s"]) / (math.pi * dk * dk * ph.C_LIGHT * (Bk * Bk / (8.0 * math.pi)))) / (1.0 + zk)
        p_ratios["R_over_Rkang_z"].append(rr["R_blob_cm"] / R_k_z)
        p_ratios["B_over_Bkang"].append(rr["B_G"] / Bk)
        p_ratios["G_over_dkang"].append(rr["Gamma"] / dk)
        p_ratios["PB_over_PBkang_corr"].append(PB_k1 / (PB_k_pub_2s / ((1.0 + zk) ** 2)))
        p_ratios["Pnoncold_over_kangA"].append((PB_k53 + Pe_r + Ppb_r) / ((PB_k_pub_2s * (5.0 / 3.0) + Pe_k_pub_2s) / ((1.0 + zk) ** 2)))
        p_ratios["Pnoncold_over_kangB"].append((PB_k53 + Pe_r + Ppb_r) / (PB_k_pub_2s * (5.0 / 3.0) / ((1.0 + zk) ** 2) + Pe_k_pub_2s * (1.0 + zk)))

        r_in_b, st_in_b = solve_xi_min_power(Pp0_r, PB_k53, Pe_r + Ppb_r, Q_in)
        r_in_m, st_in_m = solve_xi_min_power(Pp0_r, PB_k53, Pe_r + Ppm_r, Q_in)
        r_w10_b, st_w10_b = solve_xi_min_power(Pp0_r, PB_k53, Pe_r + Ppb_r, Q_w10)
        r_w10_m, st_w10_m = solve_xi_min_power(Pp0_r, PB_k53, Pe_r + Ppm_r, Q_w10)
        r_gs_b, st_gs_b = solve_xi_min_power(Pp0_r, PB_k1, Pe_r + Ppb_r, Q_gs13)
        r_gs_m, st_gs_m = solve_xi_min_power(Pp0_r, PB_k1, Pe_r + Ppm_r, Q_gs13)

        xrows.append({
            "kang_j2000": jn, "kang_name": kb["source_name"], "cgrabs_name": rr["cgrabs_name"],
            "rod_assoc": rr["association"], "blazar_class": rr["blazar_class"], "match_note": match_note,
            "z_kang": kr["z"], "z_rod": rr["z"],
            "xiA_kangA_gs13": kb["xiA_min_gs13_caseA"], "xiA_kangB_gs13": kb["xiA_min_gs13_caseB"],
            "xiA_rodBest_gs13": r_gs_b, "st_rodBest_gs13": st_gs_b,
            "xiA_rodMin_gs13": r_gs_m, "st_rodMin_gs13": st_gs_m,
            "xiA_kangA_w10": kb["xiA_min_w10_caseA"], "xiA_kangB_w10": kb["xiA_min_w10_caseB"],
            "xiA_rodBest_w10": r_w10_b, "st_rodBest_w10": st_w10_b,
            "xiA_rodMin_w10": r_w10_m, "st_rodMin_w10": st_w10_m,
            "xiA_kangA_in_ic": kb["xiA_min_in_ic_caseA"], "xiA_kangB_in_ic": kb["xiA_min_in_ic_caseB"],
            "xiA_rodBest_in_ic": r_in_b, "st_rodBest_in_ic": st_in_b,
            "xiA_rodMin_in_ic": r_in_m, "st_rodMin_in_ic": st_in_m,
        })

    out_csv = os.path.join(OUT_DIR, "kang_rodrigues_crossmatch_23.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(xrows[0].keys()))
        w.writeheader()
        w.writerows(xrows)

    xsum = {
        "N_matched": len(xrows),
        "n_with_Lp_best_gt_0": n_xm_lp_best,
        "param_ratios_vs_kang": {
            k: {"med": float(np.median(v)), "p16": float(np.percentile(v, 16)), "p84": float(np.percentile(v, 84))}
            for k, v in p_ratios.items()
        },
    }
    for cal in ("gs13", "w10", "in_ic"):
        xsum[cal] = {}
        for tag, col in [
            ("kang_caseA", f"xiA_kangA_{cal}"), ("kang_caseB", f"xiA_kangB_{cal}"),
            ("rod_best_Lp", f"xiA_rodBest_{cal}"), ("rod_min_Lp", f"xiA_rodMin_{cal}"),
        ]:
            vals = [x[col] for x in xrows]
            fin = [v for v in vals if math.isfinite(v)]
            xsum[cal][tag] = {
                "n_bound": sum(1 for v in fin if v > 1.0001),
                "n_uncon": sum(1 for v in fin if v <= 1.0001),
                "n_infeas": sum(1 for v in vals if math.isinf(v)),
                "fin_med": float(np.median(fin)) if fin else None,
            }
        print(f"  Cross-match ({cal:5s}, N={len(xrows)}): Kang A/B inf={xsum[cal]['kang_caseA']['n_infeas']}--{xsum[cal]['kang_caseB']['n_infeas']} | Rod best/min inf={xsum[cal]['rod_best_Lp']['n_infeas']}/{xsum[cal]['rod_min_Lp']['n_infeas']} (fin_med={xsum[cal]['rod_best_Lp']['fin_med']:.2f}/{xsum[cal]['rod_min_Lp']['fin_med']:.2f})")

    rod_sum["_crossmatch_kang23"] = xsum
    with open(os.path.join(OUT_DIR, "rodrigues2024_summary.json"), "w") as f:
        json.dump(rod_sum, f, indent=2)
    return xrows, xsum


def part5_spine_sheath_polytope():
    print("\n=== PART 5: Spine-Sheath Two-Zone Feasibility Polytope ===")
    # Representative structured jet (Ghisellini, Tavecchio & Chiaberge 2005-style geometry):
    # Fast spine (G_s=15, R_s) inside slower sheath (G_l=3, R_l=2*R_s => area ratio A_l/A_s = 3)
    # Exact relative Lorentz factor:
    G_s, G_l = 15.0, 3.0
    b_s = math.sqrt(1.0 - 1.0 / G_s**2)
    b_l = math.sqrt(1.0 - 1.0 / G_l**2)
    G_rel = G_s * G_l * (1.0 - b_s * b_l)
    # Suppose total two-sided lobe+rad power budget P_cap = 1.0e46 erg/s,
    # pure e-p proton power P_{p0,s} = 3.0e46, P_{p0,l} = 6.0e46 (slower sheath carries more particles),
    # non-ion powers P_Bs+P_es = 1.5e45, P_Bl+P_el = 1.0e45.
    Pp0_s, Pp0_l = 3.0e46, 6.0e46
    P_non_ion = 2.5e45
    P_cap = 1.0e46
    P_rem = P_cap - P_non_ion  # 7.5e45 erg/s => 3.0e46/(xi_s/A_s) + 6.0e46/(xi_l/A_l) <= 7.5e45
    # Mutual Compton-rocket drag on spine by sheath photons (boosted by G_rel^2!):
    # Sheath observed luminosity L_l -> comoving sheath U'_l = L_l / (4 pi R_l^2 c G_l^4)
    # In spine frame, energy density is amplified by G_rel^2 * (1 + b_rel^2/3)!
    R_s = 1.0e16
    R_l = 2.0e16
    L_l_obs = 5.0e44  # representative sheath UV/X-ray luminosity (erg/s)
    U_l_in_l = L_l_obs / (4.0 * math.pi * R_l * R_l * ph.C_LIGHT * (G_l**4))
    U_l_in_s_eff = U_l_in_l * (G_rel**2)
    mu_iso, w_iso, _ = ph.blr_angle_distribution(24, r_ratio=0.0, theta_blr_deg=90.0)
    g_s, pdf_s = make_log_grid_pdf_pl(50.0, 1.0e4, 2.3, n_g=32)
    gm_s, _ = ph.single_pl_moments(50.0, 1.0e4, 2.3)
    # Treat sheath radiation as quasi-isotropic in sheath frame (transform by G_rel!)
    fz_s_by_l, _ = ph.comoving_kn_rates_distribution(g_s, pdf_s, G_rel, 10.0, U_l_in_l, mu_iso, w_iso, 16, 16, thomson_only=False)
    t_dyn_s = G_s * (R_s / ph.C_LIGHT)
    xiA_s_max = ph.cr_xi_over_A_max(fz_s_by_l, gm_s, G_s, t_dyn_s, delta_frac=0.5)
    # Also compute exact spine-sheath power boundary curve xi_l/A_l vs xi_s/A_s
    # Note: min feasible xi_s/A_s when xi_l/A_l -> inf is Pp0_s / P_rem = 4.0
    #       min feasible xi_l/A_l when xi_s/A_s -> inf is Pp0_l / P_rem = 8.0
    poly = {
        "G_s": G_s, "G_l": G_l, "G_rel": G_rel,
        "Pp0_s": Pp0_s, "Pp0_l": Pp0_l, "P_non_ion": P_non_ion, "P_cap": P_cap,
        "L_l_obs_erg_s": L_l_obs, "U_l_in_sheath": U_l_in_l,
        "U_l_in_spine_eff": U_l_in_s_eff,
        "xiA_s_min_asymp": Pp0_s / P_rem,
        "xiA_l_min_asymp": Pp0_l / P_rem,
        "xiA_s_max_mutual_cr_kn": xiA_s_max,
        "xiA_l_min_at_s_max": (Pp0_l / (P_rem - Pp0_s / xiA_s_max)) if (math.isfinite(xiA_s_max) and Pp0_s / xiA_s_max < P_rem) else Pp0_l / P_rem,
        "equal_ratio_xiA_min": (Pp0_s + Pp0_l) / P_rem,
    }
    print(f"  G_rel={G_rel:.3f}, U'_l={U_l_in_l:.2e} erg/cm^3, xi/A_s_max(mutual CR)={xiA_s_max:.2f}")
    print(f"  Equal-ratio (xi_s=xi_l): >= {poly['equal_ratio_xiA_min']:.2f}; asymptotes: xi_s>={poly['xiA_s_min_asymp']:.2f}, xi_l>={poly['xiA_l_min_asymp']:.2f}")
    print(f"  At L_l=5e45 erg/s (10x brighter sheath): scaling xi_s_max -> {xiA_s_max/10.0:.2f} (10x tighter!)")
    with open(os.path.join(OUT_DIR, "spine_sheath_example.json"), "w") as f:
        json.dump(poly, f, indent=2)
    return poly


def make_figures(abl_rows, gm_rows, kang_src, mc_env_caseA, mc_env_caseB, rod_out, rod_sum):
    plt.rcParams.update({"font.size": 10, "figure.dpi": 160, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Full KN + Flattened-BLR Compton-rocket ablation
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for tb in [15.0, 30.0, 60.0, 90.0]:
        sub = [r for r in abl_rows if r["theta_BLR_deg"] == tb and r["r_over_R_BLR"] > 0]
        xs = [r["r_over_R_BLR"] for r in sub]
        ys = [r["xi_over_A_max_kn"] for r in sub]
        ax1.plot(xs, ys, marker="o", ms=4, lw=1.8, label=rf"$\theta_{{\rm BLR}}={tb:.0f}^\circ$ (KN)")
    sub90 = [r for r in abl_rows if r["theta_BLR_deg"] == 90.0 and r["r_over_R_BLR"] > 0]
    ax1.plot([r["r_over_R_BLR"] for r in sub90], [r["xi_over_A_max_thomson"] for r in sub90],
             "k--", lw=1.5, label=r"$\theta_{\rm BLR}=90^\circ$ (Thomson)")
    ax1.axhline(1.0, color="crimson", ls=":", lw=1.2, label=r"pure $e^-p$ ($\xi/A=1$)")
    ax1.set_yscale("log")
    ax1.set_ylim(0.5, 1e4)
    ax1.text(1.12, 3.0, "For $r\\geq 1.5$:\nBLR behind jet\n($\\xi/A_{\\max}\\to\\infty$)", fontsize=7.5, color="0.3", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8", alpha=0.9))
    ax1.set_xlim(0.15, 1.65)
    ax1.set_xlabel(r"Dissipation height $R_{\rm diss}/R_{\rm BLR}$")
    ax1.set_ylabel(r"Max allowed $(\xi/A)_{\max}^{\rm CR}$")
    ax1.set_title("Compton-Rocket Ceiling: KN & BLR Flattening")
    ax1.legend(fontsize=8, loc="upper left")

    gms = [r["gamma_min"] for r in gm_rows]
    ax2.plot(gms, [r["xiA_max_BLR_Th"] for r in gm_rows], "k--o", ms=4, label="BLR Ly$\\alpha$ (Thomson)")
    ax2.plot(gms, [r["xiA_max_BLR_KN"] for r in gm_rows], "C0-s", ms=4, label="BLR Ly$\\alpha$ (Full KN)")
    ax2.plot(gms, [r["xiA_max_IR_KN"] for r in gm_rows], "C2-^", ms=4, label="IR Torus 0.3 eV (Full KN)")
    ax2.axhline(31.0, color="purple", ls="-.", lw=1.2, label="Sikora (2016) avg $\\xi\\approx 31$")
    ax2.axhline(1.0, color="crimson", ls=":", lw=1.2)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_ylim(0.02, 55.0)
    ax2.set_xlabel(r"Minimum electron Lorentz factor $\gamma_{\min}$")
    ax2.set_ylabel(r"$(\xi/A)_{\max}^{\rm CR}$")
    ax2.set_title(r"Sensitivity to $\gamma_{\min}$ ($\Gamma=15$, $r=0$, $t_{\rm var}=1$ d)")
    ax2.text(13.5, 9.5, "IR Torus (0.3 eV, KN):\nno deceleration\n($(\\xi/A)_{\\max}=\\infty$)", fontsize=7.5, color="C2", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="C2", alpha=0.9))
    ax2.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_kn_compton_rocket.png"))
    plt.close(fig)

    # Fig 2: Kang 2014 30 LSP blazars per-source bounds — LEADING with (1+z)^2-corrected Case A & Case B!
    fig, ax = plt.subplots(figsize=(11.8, 5.4))
    ks = sorted(kang_src, key=lambda r: (r["xiA_min_in_ic_caseA"], r["xiA_min_in_ic_caseB"]))
    x = np.arange(len(ks))
    cap_inf = 600.0
    y_A = [min(r["xiA_min_in_ic_caseA"], cap_inf) if math.isfinite(r["xiA_min_in_ic_caseA"]) else cap_inf for r in ks]
    y_B = [min(r["xiA_min_in_ic_caseB"], cap_inf) if math.isfinite(r["xiA_min_in_ic_caseB"]) else cap_inf for r in ks]
    y_pub = [min(r["xiA_min_in_ic"], cap_inf) if math.isfinite(r["xiA_min_in_ic"]) else cap_inf for r in ks]
    y_cons = [r["xiA_min_cons_caseA"] for r in ks]
    y_cr = [min(r["xiA_max_cr_blr_kn"], 2000.0) for r in ks]
    y_tav = [min(r["xiA_max_tav_e1"], 2000.0) for r in ks]

    for xi_idx, (ya, yb) in enumerate(zip(y_A, y_B)):
        ax.plot([xi_idx, xi_idx], [ya, yb], color="C0", lw=1.8, alpha=0.55, zorder=2)
    ax.scatter(x, y_A, marker="o", c="C0", s=38, zorder=4, label=r"Lower (Case A, $/(1+z)^2$): Ineson IC, $f_{\rm duty}=1$ (600 = $\infty$)")
    ax.scatter(x, y_B, marker="^", c="C1", s=42, zorder=4, label=r"Lower (Case B, $N_{\rm tot}$ fixed): Ineson IC, $f_{\rm duty}=1$ (600 = $\infty$)")
    ax.scatter(x, y_pub, marker="x", c="0.55", s=26, alpha=0.7, zorder=3, label="Comparison: published Table 2 (Ineson IC, 2-sided)")
    ax.scatter(x, y_cons, marker="v", c="C2", s=24, alpha=0.8, zorder=3, label=r"Lower (Case A cons.): $f_W=20, f_{\rm duty}=0.1$")
    ax.plot(x, y_cr, "C3-o", ms=3, lw=1.2, alpha=0.85, label=r"Upper: KN Compton-rocket ($r=0.5R_{\rm BLR}$)")
    ax.plot(x, y_tav, "C4--", lw=1.2, alpha=0.85, label=r"Upper: Tavecchio (2025) $\epsilon_e=\delta_{\rm nth}=1$")
    ax.axhline(31.0, color="purple", ls="-.", lw=1.1, label=r"Sikora (2016) avg $\xi\approx 31$")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_yscale("log")
    ax.set_ylim(0.08, 15000)
    ax.set_xticks(x)
    ax.set_xticklabels([r["source_name"] for r in ks], rotation=65, ha="right", fontsize=7.5)
    ax.set_ylabel(r"Comoving lepton-to-ion ratio $\xi/A$")
    ax.set_title(r"Kang et al. (2014) 30 LSP Blazars: $(1+z)^2$-Corrected Two-Sided Bounds (Case A–Case B)")
    ax.legend(fontsize=7.6, loc="upper left", ncol=2, framealpha=0.95)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_kang2014_per_source.png"))
    plt.close(fig)

    # Fig 3: Rodrigues 2024 324 blazars — LEADING with lepto-hadronic fits (Lp_p_inj included)!
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8))
    groups_plot = [
        ("FSRQ\n(N=241)", "FSRQ_241"),
        ("BL Lac\n(N=77)", "BLLac_77"),
        ("Non-lep\n(N=62)", "NonLep_62"),
    ]
    modes_plot = [
        ("Best-fit $L'_p$", "best_fit_Lp", "C3"),
        (r"$1\sigma$ min $L'_p$", "min_1sig_Lp", "C1"),
        (r"$L'_p=0$ (comp.)", "lep0_comparison", "0.55"),
    ]
    xg = np.arange(len(groups_plot))
    width = 0.24
    for mi, (mlbl, mkey, col) in enumerate(modes_plot):
        inf_mad = [100.0 * rod_sum[gk][mkey]["n_infeas_mad14"] / rod_sum[gk]["N"] for _, gk in groups_plot]
        inf_edd = [100.0 * rod_sum[gk][mkey]["n_infeas_edd"] / rod_sum[gk]["N"] for _, gk in groups_plot]
        offs = (mi - 1) * width
        bars = ax1.bar(xg + offs, inf_mad, width=width, color=col, alpha=0.85, edgecolor="k", lw=0.6, label=f"MAD14: {mlbl}")
        ax1.scatter(xg + offs, inf_edd, marker="D", s=34, color="k", facecolor="white", zorder=5,
                    label="Eddington infeasible (%)" if mi == 0 else None)
        for bx, val, eval_edd, (_, gk) in zip(xg + offs, inf_mad, inf_edd, groups_plot):
            cnt_m = rod_sum[gk][mkey]["n_infeas_mad14"]
            cnt_e = rod_sum[gk][mkey]["n_infeas_edd"]
            y_top = max(val, eval_edd) + 2.6
            ax1.text(bx, y_top, f"{cnt_m}\n({cnt_e})", ha="center", va="bottom", fontsize=7.0, fontweight="bold", linespacing=1.05)
    ax1.set_xticks(xg)
    ax1.set_xticklabels([lbl for lbl, _ in groups_plot])
    ax1.set_ylim(0, 96)
    ax1.set_ylabel("Power-infeasible fraction (%)")
    ax1.set_title(r"Rodrigues (2024): Impact of $L'_{p,\rm inj}$ on MAD14 & Eddington")
    ax1.text(0.02, 0.56, "Labels: MAD14\n(Eddington) counts", transform=ax1.transAxes, fontsize=7.2, color="0.3",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.8", alpha=0.9))
    ax1.legend(fontsize=7.6, loc="upper left")

    # Right panel of Fig 3: Cooled steady-state KN CR90 windows showing BOTH dynamical-time choices!
    fsrq_blob = [r for r in rod_out if r["blazar_class"] == "FSRQ" and math.isfinite(r["xiA_min_mad14_best"]) and math.isfinite(r["xiA_max_cr_blr90"])]
    fsrq_diss = [r for r in rod_out if r["blazar_class"] == "FSRQ" and math.isfinite(r["xiA_min_mad14_best"]) and math.isfinite(r["xiA_max_cr_blr90_diss"])]
    # Vertical connectors for pair-requiring (xi_min > 1) sources finite in both dynamical times
    for r in fsrq_blob:
        if r["xiA_min_mad14_best"] > 1.0001 and math.isfinite(r["xiA_max_cr_blr90_diss"]):
            ax2.plot([r["xiA_min_mad14_best"], r["xiA_min_mad14_best"]],
                     [r["xiA_max_cr_blr90"], r["xiA_max_cr_blr90_diss"]],
                     color="0.55", lw=0.9, alpha=0.65, zorder=2)
    ax2.scatter([r["xiA_min_mad14_best"] for r in fsrq_blob], [r["xiA_max_cr_blr90"] for r in fsrq_blob],
                s=22, alpha=0.72, c="C0", marker="o", zorder=4,
                label=r"Cooled SS CR90 ($t_{\rm dyn,blob}=\Gamma R'_b/c$)")
    ax2.scatter([r["xiA_min_mad14_best"] for r in fsrq_diss], [r["xiA_max_cr_blr90_diss"] for r in fsrq_diss],
                s=20, alpha=0.68, c="C1", marker="v", zorder=3,
                label=r"Cooled SS CR90 ($t_{\rm dyn,diss}=R_{\rm diss}/\beta c$)")
    # Highlight PKS 2325+093 explicitly (blob & diss)
    p2325 = [r for r in rod_out if r["association"] == "PKS 2325+093"]
    if p2325:
        r0 = p2325[0]
        ax2.scatter([r0["xiA_min_mad14_best"]], [r0["xiA_max_cr_blr90"]], s=55, facecolor="none", edgecolor="crimson", lw=1.4, zorder=6)
        ax2.annotate(
            f"PKS 2325+093\n[{r0['xiA_min_mad14_best']:.2f}, {r0['xiA_max_cr_blr90']:.0f}] (blob)\n[{r0['xiA_min_mad14_best']:.2f}, {r0['xiA_max_cr_blr90_diss']:.0f}] (diss)",
            xy=(r0["xiA_min_mad14_best"], r0["xiA_max_cr_blr90"]),
            xytext=(11.5, 195.0), fontsize=6.9, color="crimson",
            arrowprops=dict(arrowstyle="->", color="crimson", lw=0.9),
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="crimson", alpha=0.92),
        )
    lim = [4e-4, 1e4]
    ax2.plot(lim, lim, "k--", lw=1.2, label=r"Feasibility edge ($\xi_{\min}=\xi_{\max}$)")
    ax2.fill_between(lim, [4e-4, 4e-4], lim, color="crimson", alpha=0.07, label="Infeasible (drag exceeds inertia)")
    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlim(0.7, 2e3); ax2.set_ylim(4e-4, 2e4)
    ax2.set_xlabel(r"Lower bound $(\xi/A)_{\min}^{\rm MAD14}$ (with $L'_{p,\rm best}$)")
    ax2.set_ylabel(r"Cooled SS upper bound $(\xi/A)_{\max}^{\rm CR90}$ (H+He$\,$II KN)")
    fsrq_b = rod_sum["FSRQ_241"]["best_fit_Lp"]
    fsrq_m = rod_sum["FSRQ_241"]["min_1sig_Lp"]
    ax2.set_title(r"FSRQ Cooled Steady-State Windows (Both $t_{\rm dyn}$ Choices)")
    ax2.text(
        6.5, 6.5e-4,
        f"Cooled SS feasible FSRQs (best / $1\\sigma$ min, of 241;\n"
        f"170 / 207 MAD14-feasible):\n"
        f"$t_{{\\rm dyn,blob}}$: {fsrq_b['n_feas_mad14_cr90']} / {fsrq_m['n_feas_mad14_cr90']} (matter), "
        f"{fsrq_b['n_feas_mad14_cr90_prel']} / {fsrq_m['n_feas_mad14_cr90_prel']} (+$U'_{{p,\\rm rel}}$ or +mag)\n"
        f"$t_{{\\rm dyn,diss}}$: {fsrq_b['n_feas_mad14_cr90_diss']} / {fsrq_m['n_feas_mad14_cr90_diss']} (matter), "
        f"{fsrq_b['n_feas_mad14_cr90_diss_mag_prel']} / {fsrq_m['n_feas_mad14_cr90_diss_mag_prel']} (+mag+$U'_{{p,\\rm rel}}$)",
        fontsize=6.9, bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="0.75", alpha=0.95),
    )
    ax2.legend(fontsize=7.2, loc="upper right", framealpha=0.95)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_rodrigues2024_windows.png"))
    plt.close(fig)

    # Fig 4: Corrected Case A & Case B Kang MC systematic envelope + Spine-sheath polytope
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8))
    labels = [f"{m['cal']}\nfd≥{m['f_duty_lo']}, fl≥{m['f_lobe_lo']}" for m in mc_env_caseA]
    yp = np.arange(len(mc_env_caseA))
    dy = 0.16
    for env, offset, col, lbl in [
        (mc_env_caseA, -dy, "C0", r"Case A ($/(1+z)^2$): 16–84% & 5–95%"),
        (mc_env_caseB, +dy, "C1", r"Case B ($N_{\rm tot}$ fixed): 16–84% & 5–95%"),
    ]:
        meds = [m["med_xiA"] for m in env]
        lo16 = [m["med_xiA"] - m["xiA_16"] for m in env]
        hi84 = [m["xiA_84"] - m["med_xiA"] for m in env]
        lo05 = [m["med_xiA"] - m["xiA_05"] for m in env]
        hi95 = [m["xiA_95"] - m["med_xiA"] for m in env]
        ax1.errorbar(meds, yp + offset, xerr=[lo05, hi95], fmt="none", ecolor=col, alpha=0.35, lw=2.8, capsize=0)
        ax1.errorbar(meds, yp + offset, xerr=[lo16, hi84], fmt="o", ms=4.5, color=col, ecolor=col, lw=1.6, capsize=3.5, label=lbl)
    ax1.axvline(31.0, color="purple", ls="-.", lw=1.2, label=r"Sikora (2016) $\xi\approx 31$")
    ax1.axvline(1.0, color="k", ls=":", lw=1.0)
    ax1.set_xscale("log")
    ax1.set_ylim(-1.75, 7.6)
    ax1.set_yticks(yp)
    ax1.set_yticklabels(labels, fontsize=7.5)
    ax1.set_xlabel(r"Cond. finite sample median $(\xi/A)_{\min}$ (Kang 2014 corrected, $N_{\rm MC}=50{,}000$)")
    ax1.set_title(r"Corrected Systematic Envelope: Case A vs Case B")
    ax1.legend(fontsize=7.3, loc="lower right", framealpha=0.95)

    with open(os.path.join(OUT_DIR, "spine_sheath_example.json")) as f:
        sp = json.load(f)
    xis = np.linspace(sp["xiA_s_min_asymp"] * 1.05, 80.0, 400)
    P_rem = sp["P_cap"] - sp["P_non_ion"]
    xil = sp["Pp0_l"] / (P_rem - sp["Pp0_s"] / xis)
    ax2.plot(xis, xil, "C0-", lw=2.0, label="Lobe power boundary")
    ax2.fill_between(xis, xil, 100.0, where=(xis <= sp["xiA_s_max_mutual_cr_kn"]), color="C2", alpha=0.22, label="Feasible (nominal $L_\\ell$)")
    if math.isfinite(sp["xiA_s_max_mutual_cr_kn"]):
        ax2.axvline(sp["xiA_s_max_mutual_cr_kn"], color="C3", ls="--", lw=1.5, label=f"Mutual CR ($L_\\ell=5\\times10^{{44}}$)")
        ax2.axvline(sp["xiA_s_max_mutual_cr_kn"] / 3.0, color="C1", ls=":", lw=1.5, label=f"Mutual CR ($3\\times$ brighter $L_\\ell$)")
    ax2.plot(xis, xis, "k:", lw=1.0, label=r"$\xi_s/A_s = \xi_\ell/A_\ell$")
    ax2.set_xlim(0, 80); ax2.set_ylim(0, 80)
    ax2.set_xlabel(r"Spine ratio $\xi_s / A_s$ ($\Gamma_s=15$)")
    ax2.set_ylabel(r"Sheath ratio $\xi_\ell / A_\ell$ ($\Gamma_\ell=3$)")
    ax2.set_title(rf"Spine–Sheath Feasible Polytope ($\Gamma_{{\rm rel}}={sp['G_rel']:.2f}$)")
    ax2.legend(fontsize=7.5, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_envelope_and_spine_sheath.png"))
    plt.close(fig)

    # Fig 5: Kang P_r radiative audit (R_noz vs R_z) + 23/30 Kang x Rodrigues cross-match at 151 MHz lobe powers
    with open(os.path.join(OUT_DIR, "kang2014_mc_summary.json")) as f:
        km = json.load(f)
    pa = km["kang_table2_audit"]["pr_radiative_audit"]
    xm = rod_sum["_crossmatch_kang23"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7))
    lz = np.array(pa["per_source_log1pz"])
    dn = np.array(pa["per_source_dPr_noz"])
    dz = np.array(pa["per_source_dPr_z"])
    m28 = np.array(pa["per_source_is_normal28"])
    ax1.scatter(lz[m28], dz[m28], marker="s", s=34, c="C3", alpha=0.85,
                label=rf"$R_z = c\delta t_{{\rm var}}/(1+z)$: slope $={pa['R_z_28_slope_vs_log1pz']:+.2f}$ ($r={pa['R_z_28_corr_with_log1pz']:+.3f}$)")
    ax1.scatter(lz[m28], dn[m28], marker="o", s=34, c="C0", alpha=0.9,
                label=rf"$R_{{\rm noz}} = c\delta t_{{\rm var}}$: med $={pa['R_noz_all30_med_dex']:+.3f}$, std $={pa['R_noz_all30_std_dex']:.3f}$ dex")
    ax1.scatter(lz[~m28], dn[~m28], marker="D", s=40, facecolor="none", edgecolor="C0", lw=1.4,
                label=r"2 outliers (0.43 d at $R_{\rm noz}$)")
    xgrid = np.linspace(0.0, 0.58, 50)
    ax1.plot(xgrid, 3.0 * xgrid, "C3--", lw=1.2, alpha=0.75, label=r"$+3\log_{10}(1+z)$ volume deficit")
    ax1.axhline(0.0, color="k", ls=":", lw=1.0)
    ax1.set_xlim(-0.02, 0.60)
    ax1.set_ylim(-0.25, 1.85)
    ax1.set_xlabel(r"$\log_{10}(1 + z)$")
    ax1.set_ylabel(r"$\log_{10} P_{r,\rm pub} - \log_{10}(\frac{1}{4}\Gamma^2 L'_{\rm rad})$ [dex]")
    ax1.set_title(r"Kang (2014) $P_r$ Audit: SED Code Used $R = c\delta t_{\rm var}$")
    ax1.legend(fontsize=7.4, loc="upper left", framealpha=0.95)

    cals = [(r"GS13" + "\n" + r"($\kappa_B=1$)", "gs13"), (r"Willott" + "\n" + r"($f_W=10$)", "w10"), (r"Ineson IC" + "\n" + r"($\kappa_B=5/3$)", "in_ic")]
    series = [
        ("Kang Case A", "kang_caseA", "C0"),
        ("Kang Case B", "kang_caseB", "C1"),
        (r"Rodrigues 24 (best $L'_p$)", "rod_best_Lp", "C3"),
        (r"Rodrigues 24 ($1\sigma$ min $L'_p$)", "rod_min_Lp", "C2"),
    ]
    xc = np.arange(len(cals))
    w = 0.19
    for si, (slbl, skey, col) in enumerate(series):
        offs = (si - 1.5) * w
        fracs = [100.0 * xm[ck][skey]["n_infeas"] / xm["N_matched"] for _, ck in cals]
        cnts = [xm[ck][skey]["n_infeas"] for _, ck in cals]
        ax2.bar(xc + offs, fracs, width=w, color=col, alpha=0.85, edgecolor="k", lw=0.55, label=slbl)
        for bx, fv, cv in zip(xc + offs, fracs, cnts):
            ax2.text(bx, fv + 1.5, f"{cv}", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax2.set_xticks(xc)
    ax2.set_xticklabels([lbl for lbl, _ in cals])
    ax2.set_ylim(0, 84)
    ax2.set_ylabel("Lobe-infeasible fraction at $f_{\\rm duty}=1$ (%)")
    ax2.set_title(f"Independent Cross-Match ({xm['N_matched']}/30 Overlapping LSP Blazars)")
    ax2.legend(fontsize=7.4, loc="upper center", ncol=2, framealpha=0.95)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig5_pr_audit_and_crossmatch.png"))
    plt.close(fig)
    print(f"\nSaved 5 figures to {FIG_DIR}")


def main():
    t0 = time.time()
    bench = part1_benchmarks()
    abl_rows, gm_rows = part2_kn_compton_rocket_study()
    kang_src, mc_env_caseA, mc_env_caseB, _ = part3_kang2014_analysis()
    rod_out, rod_sum = part4_rodrigues2024_analysis()
    part4b_kang_rodrigues_crossmatch(kang_src, rod_out, rod_sum)
    sp = part5_spine_sheath_polytope()
    make_figures(abl_rows, gm_rows, kang_src, mc_env_caseA, mc_env_caseB, rod_out, rod_sum)
    with open(os.path.join(OUT_DIR, "benchmarks.json"), "w") as f:
        json.dump(bench, f, indent=2)
    print(f"\nTOTAL RUNTIME: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
