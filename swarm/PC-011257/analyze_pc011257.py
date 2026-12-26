#!/usr/bin/env python3
"""Main reproducible analysis for PC-011257:
Two-sided per-source and population bounds on the comoving lepton-to-ion ratio
xi = (n'_{e-} + n'_{e+}) / n'_i in gamma-ray-bright blazar jets.

Runs on 1 CPU core in ~30 seconds. Produces compact CSV/JSON outputs and figures.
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
    kang_audit = {
        "n_matching_R_no_1pz": int(m28.sum()),
        "max_abs_dlogPB_28": float(np.max(np.abs(a_pb[m28]))),
        "med_abs_dlogPB_28": float(np.median(np.abs(a_pb[m28]))),
        "max_abs_dlogPe_28": float(np.max(np.abs(np.array(dlogPe_noz)[m28]))),
        "max_abs_dlogPp_28": float(np.max(np.abs(np.array(dlogPp_noz)[m28]))),
        "one_plus_z_sq_min": float(opz2.min()), "one_plus_z_sq_med": float(np.median(opz2)), "one_plus_z_sq_max": float(opz2.max()),
        "n_tvar_missing_default_1d": n_tvar_missing,
        "tvar_outliers": tvar_outliers,
    }
    print(f"  [R1 AUDIT] Kang Table 2 matches R=c*d*t_var (no 1/(1+z)): {kang_audit['n_matching_R_no_1pz']}/30 rows (max|dlogPB|={kang_audit['max_abs_dlogPB_28']:.4f}, dlogPe={kang_audit['max_abs_dlogPe_28']:.4f}, dlogPp={kang_audit['max_abs_dlogPp_28']:.4f} dex)")
    print(f"  [R1 AUDIT] (1+z)^2 inflation: {kang_audit['one_plus_z_sq_min']:.2f}--{kang_audit['one_plus_z_sq_max']:.2f}x (med {kang_audit['one_plus_z_sq_med']:.2f}x); {n_tvar_missing}/30 lack measured t_var; outliers={tvar_outliers}")

    # Deterministic scenario table per source (ALL TWO-SIDED!)
    mu_blr_05, w_blr_05, ur_05 = ph.blr_angle_distribution(24, r_ratio=0.5, theta_blr_deg=90.0)
    mu_iso, w_iso, _ = ph.blr_angle_distribution(24, r_ratio=0.0, theta_blr_deg=90.0)
    per_src = []
    for i, r in enumerate(rows):
        L151 = float(L151_arr[i])
        PB_1s = 10 ** r["log10_PB_1s"]
        Pe_1s = 10 ** r["log10_Pe_1s"]
        Pp0_1s = 10 ** r["log10_Pp_1s"]
        Pr_1s = 10 ** r["log10_Pr_1s"]
        # TWO-SIDED powers:
        PB_k1 = 2.0 * PB_1s
        PB_k43 = 2.0 * (4.0 / 3.0) * PB_1s
        PB_k53 = 2.0 * (5.0 / 3.0) * PB_1s
        PB_k2 = 2.0 * 2.0 * PB_1s
        Pe = 2.0 * Pe_1s
        Pp0 = 2.0 * Pp0_1s
        Pr = 2.0 * Pr_1s

        # Lobe power calibrations (two-sided erg/s)
        Q_gs13 = 10 ** r["log10_Pjet151"]  # Kang Table 2 published Eq. 7 (ref [52] = Godfrey & Shabala 2013)
        Q_w5 = ph.Q_lobe_willott1999(L151, f_W=5.0)
        Q_w10 = ph.Q_lobe_willott1999(L151, f_W=10.0)
        Q_w20 = ph.Q_lobe_willott1999(L151, f_W=20.0)
        Q_in_ic = ph.Q_lobe_ineson2017_ic(L151)
        Q_in_eq = ph.Q_lobe_ineson2017_eq(L151)
        Q_gs16 = ph.Q_lobe_gs16_debiased(L151, L151_med, ph.Q_lobe_ineson2017_ic(L151_med), beta_L=0.3)

        # Scenarios (xi/A_min):
        s1_gs13_2s, st1 = solve_xi_min_power(Pp0, PB_k1, Pe, Q_gs13)         # isolates exact 2x convention shift
        s2_w10, st2 = solve_xi_min_power(Pp0, PB_k53, Pe, Q_w10)            # Willott f=10, kappa_B=5/3
        s3_in_ic, st3 = solve_xi_min_power(Pp0, PB_k53, Pe, Q_in_ic)        # Ineson 2017 IC FRII
        s4_in_eq, st4 = solve_xi_min_power(Pp0, PB_k53, Pe, Q_in_eq)        # Ineson 2017 equipartition
        s5_gs16, st5 = solve_xi_min_power(Pp0, PB_k53, Pe, Q_gs16)          # GS16 flattened slope
        s7_cons, st7 = solve_xi_min_power(Pp0, PB_k43, Pe, Q_w20 / 0.1)     # extreme f_W=20, f_duty=0.1

        # R1 (1+z)^2 bug sensitivity: Case A (Table 2 only: divide PB, Pe, Pp0 by (1+z)^2),
        # Case B (if SED fit used R=c*d*t_var: divide PB by (1+z)^2, multiply BOTH Pe and Pp0 by (1+z) to preserve Pe/Pp0!)
        opz = 1.0 + r["z"]
        opz2 = opz * opz
        s_gs13_A, st_gs13_A = solve_xi_min_power(Pp0 / opz2, PB_k1 / opz2, Pe / opz2, Q_gs13)
        s_w10_A, st_w10_A = solve_xi_min_power(Pp0 / opz2, PB_k53 / opz2, Pe / opz2, Q_w10)
        s_in_A, st_in_A = solve_xi_min_power(Pp0 / opz2, PB_k53 / opz2, Pe / opz2, Q_in_ic)
        s_gs13_B, st_gs13_B = solve_xi_min_power(Pp0 * opz, PB_k1 / opz2, Pe * opz, Q_gs13)
        s_w10_B, st_w10_B = solve_xi_min_power(Pp0 * opz, PB_k53 / opz2, Pe * opz, Q_w10)
        s_in_B, st_in_B = solve_xi_min_power(Pp0 * opz, PB_k53 / opz2, Pe * opz, Q_in_ic)

        # Also legacy 1-sided Kang benchmark (1-sided Pp0/(Q_gs13 - PB_1s - Pe_1s))
        s0_kang_1s, _ = solve_xi_min_power(Pp0_1s, PB_1s, Pe_1s, Q_gs13)

        # Upper bounds: Tavecchio+2025 Eq. (7) (using delta_nth, NOT Doppler!) + KN Compton-rocket
        gb = r["gamma_b"]
        gmax = 100.0 * gb
        _, g_mean, g2_mean = ph.broken_pl_moments(r["gamma_min"], gb, gmax, r["p1"], r["p2"])
        xi_tav_e1 = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=1.0, eps_e=1.0, Gamma_u=2.0)
        xi_tav_e01_pure = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=1.0, eps_e=0.1, Gamma_u=2.0)
        xi_tav_e01_hyb = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=0.1, eps_e=0.1, Gamma_u=2.0)
        xi_tav_e1_Gu3 = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=1.0, eps_e=1.0, Gamma_u=3.0)
        f_duty_max_ep = Q_in_ic / (PB_k53 + Pe + Pp0)
        f_duty_max_pair = Q_in_ic / (PB_k53 + Pe)

        gg, pp = make_log_grid_pdf_bpl(r["gamma_min"], gb, gmax, r["p1"], r["p2"], n_g=32)
        t_dyn = (r["delta"] ** 2) * (r["t_var_used_day"] * 86400.0) / (1.0 + r["z"])
        fz_blr, _ = ph.comoving_kn_rates_distribution(gg, pp, r["delta"], 10.2, 2.65e-2 * ur_05, mu_blr_05, w_blr_05, 16, 16, thomson_only=False)
        fz_ir, _ = ph.comoving_kn_rates_distribution(gg, pp, r["delta"], 0.3, 2.12e-4, mu_iso, w_iso, 16, 16, thomson_only=False)
        xi_cr_blr = ph.cr_xi_over_A_max(fz_blr, g_mean, r["delta"], t_dyn, delta_frac=0.5)
        xi_cr_ir = ph.cr_xi_over_A_max(fz_ir, g_mean, r["delta"], t_dyn, delta_frac=0.5)

        per_src.append({
            "j2000_name": r["j2000_name"], "source_name": r["source_name"], "z": r["z"],
            "F151_Jy": r["F151_Jy"], "log10_L151": math.log10(L151),
            "gamma_min": r["gamma_min"], "g_mean": g_mean, "delta": r["delta"], "B_G": r["B_G"],
            "log10_Pjet_2s": math.log10(Pp0 + PB_k53 + Pe), "log10_Pr_2s": math.log10(Pr),
            "log10_Q_gs13": math.log10(Q_gs13), "log10_Q_w10": math.log10(Q_w10),
            "log10_Q_in_ic": math.log10(Q_in_ic), "log10_Q_in_eq": math.log10(Q_in_eq),
            "xi_kang_1s": s0_kang_1s,
            "xiA_min_gs13_2s": s1_gs13_2s, "st_gs13_2s": st1,
            "xiA_min_w10": s2_w10, "st_w10": st2,
            "xiA_min_in_ic": s3_in_ic, "st_in_ic": st3,
            "xiA_min_in_eq": s4_in_eq, "st_in_eq": st4,
            "xiA_min_gs16": s5_gs16, "st_gs16": st5,
            "xiA_min_gs13_caseA": s_gs13_A, "st_gs13_caseA": st_gs13_A,
            "xiA_min_w10_caseA": s_w10_A, "st_w10_caseA": st_w10_A,
            "xiA_min_in_ic_caseA": s_in_A, "st_in_ic_caseA": st_in_A,
            "xiA_min_gs13_caseB": s_gs13_B, "st_gs13_caseB": st_gs13_B,
            "xiA_min_w10_caseB": s_w10_B, "st_w10_caseB": st_w10_B,
            "xiA_min_in_ic_caseB": s_in_B, "st_in_ic_caseB": st_in_B,
            "xiA_min_cons_fd01_fw20": s7_cons,
            "xiA_max_cr_blr_kn": xi_cr_blr,
            "xiA_max_cr_ir_kn": xi_cr_ir,
            "xiA_max_tav_e1": xi_tav_e1,
            "xiA_max_tav_e1_Gu3": xi_tav_e1_Gu3,
            "xiA_max_tav_e01_pure": xi_tav_e01_pure,
            "xiA_max_tav_e01_hyb": xi_tav_e01_hyb,
            "f_duty_max_ep_in_ic": f_duty_max_ep,
            "f_duty_max_pair_in_ic": f_duty_max_pair,
        })

    out_csv = os.path.join(OUT_DIR, "kang2014_per_source_bounds.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_src[0].keys()))
        w.writeheader()
        w.writerows(per_src)

    # Print summary across scenarios
    def summ(col):
        vals = [x[col] for x in per_src if math.isfinite(x[col])]
        n_inf = sum(1 for x in per_src if math.isinf(x[col]))
        arr = np.array(vals)
        q16, q50, q84 = np.percentile(arr, [16, 50, 84])
        return f"med={q50:6.2f} (16-84%: {q16:5.2f}--{q84:6.2f}), n_fin={len(vals)}/30, n_inf={n_inf}"

    print("  --- Deterministic two-sided xi/A bounds across Kang 2014 (30 LSP blazars) ---")
    for col in ["xi_kang_1s", "xiA_min_gs13_2s", "xiA_min_w10", "xiA_min_in_ic", "xiA_min_in_eq", "xiA_min_gs16", "xiA_min_gs13_caseA", "xiA_min_w10_caseA", "xiA_min_in_ic_caseA", "xiA_min_gs13_caseB", "xiA_min_w10_caseB", "xiA_min_in_ic_caseB", "xiA_min_cons_fd01_fw20", "xiA_max_cr_blr_kn", "xiA_max_cr_ir_kn", "xiA_max_tav_e1", "xiA_max_tav_e1_Gu3", "xiA_max_tav_e01_pure", "xiA_max_tav_e01_hyb", "f_duty_max_ep_in_ic", "f_duty_max_pair_in_ic"]:
        print(f"    {col:24s}: {summ(col)}")

    kang_audit["case_sensitivity_infeasible"] = {
        "published": {"GS13": sum(1 for x in per_src if x["st_gs13_2s"] == "infeasible"),
                      "W10": sum(1 for x in per_src if x["st_w10"] == "infeasible"),
                      "InIC": sum(1 for x in per_src if x["st_in_ic"] == "infeasible")},
        "CaseA_div_1pz2": {"GS13": sum(1 for x in per_src if x["st_gs13_caseA"] == "infeasible"),
                           "W10": sum(1 for x in per_src if x["st_w10_caseA"] == "infeasible"),
                           "InIC": sum(1 for x in per_src if x["st_in_ic_caseA"] == "infeasible")},
        "CaseB_PB_div_Pe_mul": {"GS13": sum(1 for x in per_src if x["st_gs13_caseB"] == "infeasible"),
                                "W10": sum(1 for x in per_src if x["st_w10_caseB"] == "infeasible"),
                                "InIC": sum(1 for x in per_src if x["st_in_ic_caseB"] == "infeasible")},
    }
    print(f"  [R1 AUDIT] Infeasible counts: {kang_audit['case_sensitivity_infeasible']}")

    # Count feasible BLR vs IR torus windows under Ineson IC & Willott f=10
    n_feas_blr_in = sum(1 for x in per_src if x["xiA_min_in_ic"] <= x["xiA_max_cr_blr_kn"])
    n_feas_ir_in = sum(1 for x in per_src if x["xiA_min_in_ic"] <= x["xiA_max_cr_ir_kn"])
    n_feas_blr_w10 = sum(1 for x in per_src if x["xiA_min_w10"] <= x["xiA_max_cr_blr_kn"])
    n_feas_ir_w10 = sum(1 for x in per_src if x["xiA_min_w10"] <= x["xiA_max_cr_ir_kn"])
    n_feas_tav_in = sum(1 for x in per_src if x["xiA_min_in_ic"] <= x["xiA_max_tav_e1"])
    n_feas_tav_w10 = sum(1 for x in per_src if x["xiA_min_w10"] <= x["xiA_max_tav_e1"])
    print(f"  Feasible windows (xi_min <= xi_max): InesonIC+BLR_KN={n_feas_blr_in}/30, InesonIC+IR_KN={n_feas_ir_in}/30, W10+BLR_KN={n_feas_blr_w10}/30, W10+IR_KN={n_feas_ir_w10}/30, InesonIC+Tav(e=1)={n_feas_tav_in}/30, W10+Tav(e=1)={n_feas_tav_w10}/30")

    # Monte Carlo hierarchical systematic propagation + convergence check (one size beyond production!)
    logPp0 = np.array([r["log10_Pp_1s"] for r in rows]) + math.log10(2.0)
    errPp0 = np.array([r["log10_Pp_1s_err"] for r in rows])
    logPB = np.array([r["log10_PB_1s"] for r in rows]) + math.log10(2.0)
    errPB = np.array([r["log10_PB_1s_err"] for r in rows])
    logPe = np.array([r["log10_Pe_1s"] for r in rows]) + math.log10(2.0)
    errPe = np.array([r["log10_Pe_1s_err"] for r in rows])
    logL151 = np.log10(L151_arr)

    def run_mc(N_mc, seed, f_duty_lo=1.0, f_lobe_lo=1.0, cal="ineson_ic", z_fix=None):
        rng = np.random.default_rng(seed)
        kappa_B = rng.uniform(4.0 / 3.0, 2.0, size=N_mc)
        f_duty = 10.0 ** rng.uniform(math.log10(f_duty_lo), 0.0, size=N_mc) if f_duty_lo < 1.0 else np.ones(N_mc)
        f_lobe = rng.uniform(f_lobe_lo, 1.0, size=N_mc) if f_lobe_lo < 1.0 else np.ones(N_mc)
        opz_a = np.array([1.0 + r["z"] for r in rows])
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
        # Compute per-draw sample median across 30 sources, tracking exact censoring!
        med_src = np.median(xi_req, axis=1)
        infeas_frac = float(np.mean(infeas))
        med_infeas_frac = float(np.mean(~np.isfinite(med_src)))
        uncon_frac = float(np.mean(xi_req <= 1.00001))
        # All-draw censored survival quantiles (inf treated as +inf via sort!)
        s_all = np.sort(med_src)
        def _q(p):
            v = float(s_all[min(len(s_all) - 1, int(p * len(s_all)))])
            return v if math.isfinite(v) else None
        fin_med = med_src[np.isfinite(med_src)]
        q05, q16, q50, q84, q95 = np.percentile(np.log10(fin_med), [5, 16, 50, 84, 95])
        return {
            "N_mc": N_mc, "cal": cal, "f_duty_lo": f_duty_lo, "f_lobe_lo": f_lobe_lo,
            "infeas_draw_frac": infeas_frac, "med_infeas_frac": med_infeas_frac,
            "uncon_draw_frac": uncon_frac,
            "all_draw_q05": _q(0.05), "all_draw_q16": _q(0.16), "all_draw_q50": _q(0.50),
            "all_draw_q84": _q(0.84), "all_draw_q95": _q(0.95),
            "cond_fin_med_xiA": float(10**q50), "cond_fin_16": float(10**q16), "cond_fin_84": float(10**q84),
            "cond_fin_05": float(10**q05), "cond_fin_95": float(10**q95),
            "med_xiA": float(10**q50), "xiA_16": float(10**q16), "xiA_84": float(10**q84),
            "xiA_05": float(10**q05), "xiA_95": float(10**q95),
        }

    print("  --- MC Sample-Size Convergence (Ineson IC, f_duty in [0.1,1], finite median!) ---")
    mc_conv = []
    for nmc in [2000, 10000, 50000, 200000]:
        r_mc = run_mc(nmc, seed=42 + nmc, f_duty_lo=0.1, cal="ineson_ic")
        mc_conv.append(r_mc)
        print(f"    N_mc={nmc:6d}: all_q50={r_mc['all_draw_q50']} (all_q16={r_mc['all_draw_q16']}, all_q84={r_mc['all_draw_q84']}), cond_med={r_mc['cond_fin_med_xiA']:.3f}, med_infeas={r_mc['med_infeas_frac']:.3f}")

    print("  --- MC Systematic Prior Envelope (N_mc=50000) ---")
    mc_env = [
        run_mc(50000, 101, f_duty_lo=1.0, f_lobe_lo=1.0, cal="ineson_ic"),
        run_mc(50000, 102, f_duty_lo=0.1, f_lobe_lo=1.0, cal="ineson_ic"),
        run_mc(50000, 103, f_duty_lo=0.1, f_lobe_lo=0.3, cal="ineson_ic"),
        run_mc(50000, 104, f_duty_lo=1.0, f_lobe_lo=1.0, cal="willott_5_20"),
        run_mc(50000, 105, f_duty_lo=0.1, f_lobe_lo=1.0, cal="willott_5_20"),
        run_mc(50000, 106, f_duty_lo=1.0, f_lobe_lo=1.0, cal="willott_1_20"),
        run_mc(50000, 107, f_duty_lo=1.0, f_lobe_lo=1.0, cal="gs16"),
        run_mc(50000, 108, f_duty_lo=0.1, f_lobe_lo=0.3, cal="gs16"),
    ]
    for m in mc_env:
        q50s = f"{m['all_draw_q50']:5.2f}" if m["all_draw_q50"] is not None else "  inf"
        print(f"    {m['cal']:13s} fd>={m['f_duty_lo']:.1f} fl>={m['f_lobe_lo']:.1f}: all_q50={q50s} | cond_fin={m['cond_fin_med_xiA']:5.2f} [{m['cond_fin_16']:4.2f}--{m['cond_fin_84']:5.2f}] | src_inf={m['infeas_draw_frac']:.3f} med_inf={m['med_infeas_frac']:.3f}")

    mc_case_sens = [
        run_mc(50000, 201, f_duty_lo=1.0, f_lobe_lo=1.0, cal="ineson_ic", z_fix="CaseA"),
        run_mc(50000, 202, f_duty_lo=1.0, f_lobe_lo=1.0, cal="ineson_ic", z_fix="CaseB"),
        run_mc(50000, 203, f_duty_lo=0.1, f_lobe_lo=1.0, cal="ineson_ic", z_fix="CaseA"),
    ]
    print("  --- R1 Case A/B MC Sensitivity (Ineson IC, N_mc=50000) ---")
    for tag, m in zip(["CaseA fd=1", "CaseB fd=1", "CaseA fd>=0.1"], mc_case_sens):
        q50s = f"{m['all_draw_q50']:5.2f}" if m["all_draw_q50"] is not None else "  inf"
        print(f"    {tag:14s}: all_q50={q50s} | cond_fin={m['cond_fin_med_xiA']:5.2f} [{m['cond_fin_16']:4.2f}--{m['cond_fin_84']:5.2f}] | src_inf={m['infeas_draw_frac']:.3f} med_inf={m['med_infeas_frac']:.3f}")

    with open(os.path.join(OUT_DIR, "kang2014_mc_summary.json"), "w") as f:
        json.dump({"kang_table2_audit": kang_audit, "convergence": mc_conv, "systematic_envelope": mc_env, "z_fix_sensitivity": mc_case_sens}, f, indent=2)

    return per_src, mc_conv, mc_env


def part4_rodrigues2024_analysis():
    print("\n=== PART 4: Rodrigues et al. (2024) 324 Blazars — MAD/Edd/CR/Cooling/Hadronic ===")
    rows = load_rodrigues()
    mu_iso, w_iso, _ = ph.blr_angle_distribution(20, r_ratio=0.0, theta_blr_deg=90.0)
    # R2 Quadrature convergence check right near the BLR shell (r/R_BLR = 0.977, 1.01, 1.05, 1.10)
    blr_quad_conv = []
    gg_t, pp_t = make_log_grid_pdf_pl(50.0, 1.0e4, 2.3, n_g=24)
    print("  --- [R2] BLR near-shell quadrature convergence (Gamma=15, H Ly-alpha 10.2 eV) ---")
    for rr_t in [0.977, 1.01, 1.05, 1.10]:
        m_ref, w_ref, u_ref = ph.blr_angle_distribution(128, r_ratio=rr_t, theta_blr_deg=90.0)
        fz_ref, _ = ph.comoving_kn_rates_distribution(gg_t, pp_t, 15.0, 10.2, 0.0265 * u_ref, m_ref, w_ref, 16, 16)
        row_c = {"r_over_R_BLR": rr_t, "u_ref_128": u_ref, "fz_ref_128": fz_ref}
        for nq in [16, 32, 64, 128]:
            mq, wq, uq = ph.blr_angle_distribution(nq, r_ratio=rr_t, theta_blr_deg=90.0)
            fzq, _ = ph.comoving_kn_rates_distribution(gg_t, pp_t, 15.0, 10.2, 0.0265 * uq, mq, wq, 16, 16)
            row_c[f"u_err_{nq}"] = (uq - u_ref) / u_ref
            row_c[f"fz_err_{nq}"] = (fzq - fz_ref) / abs(fz_ref)
        blr_quad_conv.append(row_c)
        print(f"    r={rr_t:.3f}: u_err(16)={row_c['u_err_16']:+.3f}, u_err(64)={row_c['u_err_64']:+.4f} | fz_err(16)={row_c['fz_err_16']:+.3f}, fz_err(64)={row_c['fz_err_64']:+.4f}")

    # He II Ly-alpha (40.8 eV, 0.05 L_disk per Rodrigues+ 2024 Sec 2.3) check at r=1.2, Gamma=15
    m_12, w_12, u_12 = ph.blr_angle_distribution(64, r_ratio=1.2, theta_blr_deg=90.0)
    fz_h12, _ = ph.comoving_kn_rates_distribution(gg_t, pp_t, 15.0, 10.2, 0.0265 * u_12, m_12, w_12, 16, 16)
    fz_he12, _ = ph.comoving_kn_rates_distribution(gg_t, pp_t, 15.0, 40.8, 0.5 * 0.0265 * u_12, m_12, w_12, 16, 16)
    print(f"  [R2] He II Ly-alpha (40.8 eV, 0.05 L_d) at r=1.2, G=15: |fz_HeII|/|fz_H| = {abs(fz_he12)/abs(fz_h12):.3f} ({abs(fz_he12)/(abs(fz_h12)+abs(fz_he12)):.3f} of total BLR drag)")

    # Exact full-KN Compton-rocket upper bound for FSRQs/NLS1 (H Ly-alpha + He II Ly-alpha + IR torus)
    # Note: uses t_dyn_blob = Gamma * R_blob / c (BH-frame blob crossing time; vs t_dyn_diss = R_diss/(beta*c))
    tdyn_ratios = []
    r_blr_ratios = []
    out = []
    for r in rows:
        R = r["R_blob_cm"]
        B = r["B_G"]
        G = r["Gamma"]
        beta = math.sqrt(1.0 - 1.0 / (G * G))
        Lp_e = r["Lp_e_inj_cgs"]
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

        # TWO-SIDED physical jet powers (cylindrical jet 2 * pi R^2 G^2 beta c U'):
        pref_cyl = 2.0 * math.pi * R * R * (G * G) * beta * ph.C_LIGHT
        PB_k53 = pref_cyl * (5.0 / 3.0) * Up_B
        PB_k43 = pref_cyl * (4.0 / 3.0) * Up_B
        Pe_inj = pref_cyl * Up_e_inj       # = 1.5 * G^2 * beta * Lp_e
        Pp0 = pref_cyl * Up_p0
        # Also literal Rodrigues Sec. 3.2 factor: 2 * (0.5 * G^2 * L') = G^2 * L'
        Pp0_g1 = Pp0 / 1.5

        # Observed gamma-ray radiative power estimate (two-sided lower bound from Fermi-LAT only;
        # bolometric Pr is typically ~2-5x larger for FSRQs due to MeV peak!)
        DL = ph.lum_dist_cm(z)
        L_gam_iso = 4.0 * math.pi * DL * DL * r["fermi_flux_cgs"]
        Pr_lat_2s = 2.0 * (4.0 / 3.0) * L_gam_iso / (G * G)  # standard isotropic comoving beaming correction

        # External radiation fields (Ghisellini & Tavecchio 2009 / Rodrigues 2024 Sec 2.3)
        U_blr_0 = 0.1 * Ld / (4.0 * math.pi * ph.C_LIGHT * Rblr * Rblr) if Rblr > 0 else 0.0
        R_torus = 2.5e18 * math.sqrt(max(Ld, 1e35) / 1.0e45)
        U_torus = 0.5 * Ld / (4.0 * math.pi * ph.C_LIGHT * R_torus * R_torus) if is_fsrq else 0.0
        U_ext_tot_lab = (U_blr_0 / (1.0 + (Rdiss / Rblr) ** 3) + U_torus) if (is_fsrq and Rblr > 0 and Rdiss > 0) else U_torus
        Up_ext = (G * G) * (1.0 + (beta * beta) / 3.0) * U_ext_tot_lab

        # Fast/slow cooling check at gamma_e_min (Thomson estimate for t_cool)
        Up_cool = Up_B + Up_ext
        t_cool_gmin = (3.0 * ph.M_E_C2_ERG) / (4.0 * ph.SIGMA_T * ph.C_LIGHT * max(Up_cool, 1e-30) * gmin)
        g_cool = (3.0 * ph.M_E_C2_ERG) / (4.0 * ph.SIGMA_T * ph.C_LIGHT * max(Up_cool, 1e-30) * t_esc)
        f_cool = ph.cooled_electron_steady_state_ratio(gmin, gmax, ae, max(g_cool, 1.0))
        Pe_ss = Pe_inj * f_cool

        # MAD / Blandford-Znajek lower bound (using cooled Pe_ss as conservative power floor!)
        Pcap_mad14 = 14.0 * Ld   # eta_MAD=1.4, eps_d=0.1
        Pcap_mad5 = 5.0 * Ld     # eta_MAD=0.5, eps_d=0.1
        Pcap_mad30 = 30.0 * Ld   # eta_MAD=3.0, eps_d=0.1
        Pcap_edd = Ledd

        xi_mad14, st_mad14 = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s, Pcap_mad14)
        xi_mad14_g1, _ = solve_xi_min_power(Pp0_g1, PB_k53, Pe_ss / 1.5 + Pr_lat_2s, Pcap_mad14)
        xi_mad5, _ = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s, Pcap_mad5)
        xi_mad30, _ = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s, Pcap_mad30)
        xi_edd, st_edd = solve_xi_min_power(Pp0, PB_k53, Pe_ss + Pr_lat_2s, Pcap_edd)

        # Tavecchio+ (2025) Eq. (7) shock-energy upper bound (using delta_nth, NOT Doppler!)
        xi_tav_e1 = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=1.0, eps_e=1.0, Gamma_u=2.0)
        xi_tav_e01_hyb = ph.tavecchio2025_xi_over_A_max(g_mean, delta_nth=0.1, eps_e=0.1, Gamma_u=2.0)

        # Exact full-KN Compton-rocket upper bound for FSRQs/NLS1 (and IR torus)
        # Note: use t_dyn = R_blob * G / c (blob crossing/travel time in BH frame = Gamma * t'_esc)
        t_dyn_blob = G * t_esc
        t_dyn_diss = (Rdiss / (beta * ph.C_LIGHT)) if Rdiss > 0 else t_dyn_blob
        xi_cr_blr_90_H = math.inf
        xi_cr_blr_90 = math.inf
        xi_cr_blr_90_mag = math.inf
        xi_cr_blr_30 = math.inf
        xi_cr_ir = math.inf
        if is_fsrq and Rblr > 0 and Rdiss > 0:
            rr = Rdiss / Rblr
            if cls == "FSRQ":
                r_blr_ratios.append(rr)
                tdyn_ratios.append(t_dyn_diss / t_dyn_blob)
            gg, pp = make_log_grid_pdf_pl(gmin, gmax, ae, n_g=24)
            # Spherical BLR (theta=90), n_mu=64 eliminates near-shell quadrature error!
            m90, w90, u90 = ph.blr_angle_distribution(64, r_ratio=rr, theta_blr_deg=90.0)
            fz90_H, _ = ph.comoving_kn_rates_distribution(gg, pp, G, 10.2, U_blr_0 * u90, m90, w90, 12, 12, thomson_only=False)
            fz90_He, _ = ph.comoving_kn_rates_distribution(gg, pp, G, 40.8, 0.5 * U_blr_0 * u90, m90, w90, 12, 12, thomson_only=False)
            fz90 = fz90_H + fz90_He
            # Flattened BLR (theta=30), n_mu=64
            m30, w30, u30 = ph.blr_angle_distribution(64, r_ratio=rr, theta_blr_deg=30.0)
            fz30_H, _ = ph.comoving_kn_rates_distribution(gg, pp, G, 10.2, U_blr_0 * u30, m30, w30, 12, 12, thomson_only=False)
            fz30_He, _ = ph.comoving_kn_rates_distribution(gg, pp, G, 40.8, 0.5 * U_blr_0 * u30, m30, w30, 12, 12, thomson_only=False)
            fz30 = fz30_H + fz30_He
            # IR torus (approx isotropic inside R_torus)
            fz_ir, _ = ph.comoving_kn_rates_distribution(gg, pp, G, 0.3, U_torus, mu_iso, w_iso, 12, 12, thomson_only=False)
            xi_cr_blr_90_H = ph.cr_xi_over_A_max(fz90_H + fz_ir, g_mean, G, t_dyn_blob, delta_frac=0.5)
            xi_cr_blr_90 = ph.cr_xi_over_A_max(fz90 + fz_ir, g_mean, G, t_dyn_blob, delta_frac=0.5)
            xi_cr_blr_90_mag = ph.cr_xi_over_A_max(
                fz90 + fz_ir, g_mean, G, t_dyn_blob, delta_frac=0.5,
                u_B_over_n_e=(Up_B / max(np_e, 1e-30)), kappa_B=5.0 / 3.0,
            )
            xi_cr_blr_30 = ph.cr_xi_over_A_max(fz30 + fz_ir, g_mean, G, t_dyn_blob, delta_frac=0.5)
            xi_cr_ir = ph.cr_xi_over_A_max(fz_ir, g_mean, G, t_dyn_blob, delta_frac=0.5)

        # Hadronic-fit relativistic proton floor (MODEL-DEPENDENT, for Lp_p_inj_min > 0)
        xi_had_max_best = math.inf
        xi_had_max_1sig = math.inf
        if r["Lp_p_inj_best_cgs"] > 0.0:
            gp_mean, _ = ph.single_pl_moments(r["gamma_p_min"], r["gamma_p_max"], r["alpha_p"])
            Up_p_rel = 3.0 * r["Lp_p_inj_best_cgs"] / (4.0 * math.pi * R * R * ph.C_LIGHT)
            np_rel = Up_p_rel / (gp_mean * ph.M_P_C2_ERG)
            xi_had_max_best = np_e / np_rel
        if r["Lp_p_inj_min_cgs"] > 0.0:
            gp_mean, _ = ph.single_pl_moments(r["gamma_p_min"], r["gamma_p_max"], r["alpha_p"])
            Up_p_rel_min = 3.0 * r["Lp_p_inj_min_cgs"] / (4.0 * math.pi * R * R * ph.C_LIGHT)
            np_rel_min = Up_p_rel_min / (gp_mean * ph.M_P_C2_ERG)
            xi_had_max_1sig = np_e / np_rel_min

        out.append({
            "cgrabs_name": r["cgrabs_name"], "association": r["association"],
            "blazar_class": cls, "z": z, "B_G": B, "Gamma": G,
            "R_diss_over_R_BLR": (Rdiss / Rblr) if (Rblr > 0 and Rdiss > 0) else math.nan,
            "gamma_e_min": gmin, "g_mean": g_mean, "f_cool": f_cool,
            "log10_L_disk": math.log10(max(Ld, 1e-30)),
            "log10_L_edd": math.log10(Ledd),
            "log10_Pp0_2s": math.log10(Pp0),
            "log10_PB_k53_2s": math.log10(PB_k53),
            "log10_Pe_ss_2s": math.log10(Pe_ss),
            "log10_Pr_lat_2s": math.log10(Pr_lat_2s),
            "xiA_min_mad14": xi_mad14, "st_mad14": st_mad14,
            "xiA_min_mad14_g1": xi_mad14_g1,
            "xiA_min_mad5": xi_mad5, "xiA_min_mad30": xi_mad30,
            "xiA_min_edd": xi_edd, "st_edd": st_edd,
            "xiA_max_cr_blr90_H": xi_cr_blr_90_H,
            "xiA_max_cr_blr90": xi_cr_blr_90,
            "xiA_max_cr_blr90_mag": xi_cr_blr_90_mag,
            "xiA_max_cr_blr30": xi_cr_blr_30,
            "xiA_max_cr_ir": xi_cr_ir,
            "xiA_max_tav_e1": xi_tav_e1, "xiA_max_tav_e01_hyb": xi_tav_e01_hyb,
            "xi_max_had_best": xi_had_max_best,
            "xi_max_had_1sig": xi_had_max_1sig,
        })

    out_csv = os.path.join(OUT_DIR, "rodrigues2024_per_source_bounds.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    # Stratified summary
    summary = {}
    for label, pred in [
        ("ALL_324", lambda x: True),
        ("FSRQ_241", lambda x: x["blazar_class"] == "FSRQ"),
        ("BLLac_77", lambda x: x["blazar_class"] in ("LBL", "IBL", "HBL")),
        ("LBL_38", lambda x: x["blazar_class"] == "LBL"),
        ("IBL_22", lambda x: x["blazar_class"] == "IBL"),
        ("HBL_17", lambda x: x["blazar_class"] == "HBL"),
        ("NonLep_62", lambda x: math.isfinite(x["xi_max_had_1sig"])),
    ]:
        sub = [x for x in out if pred(x)]
        def st_dict(col):
            vals = [x[col] for x in sub if math.isfinite(x[col])]
            n_inf = sum(1 for x in sub if math.isinf(x[col]))
            if not vals:
                return {"n_fin": 0, "n_inf": n_inf}
            q16, q50, q84 = np.percentile(vals, [16, 50, 84])
            return {"n_fin": len(vals), "n_inf": n_inf, "med": float(q50), "p16": float(q16), "p84": float(q84)}
        s = {
            "N": len(sub),
            "xiA_min_mad14": st_dict("xiA_min_mad14"),
            "xiA_min_mad14_g1": st_dict("xiA_min_mad14_g1"),
            "xiA_min_mad5": st_dict("xiA_min_mad5"),
            "xiA_min_mad30": st_dict("xiA_min_mad30"),
            "xiA_min_edd": st_dict("xiA_min_edd"),
            "xiA_max_cr_blr90_H": st_dict("xiA_max_cr_blr90_H"),
            "xiA_max_cr_blr90": st_dict("xiA_max_cr_blr90"),
            "xiA_max_cr_blr90_mag": st_dict("xiA_max_cr_blr90_mag"),
            "xiA_max_cr_blr30": st_dict("xiA_max_cr_blr30"),
            "xiA_max_cr_ir": st_dict("xiA_max_cr_ir"),
            "xiA_max_tav_e1": st_dict("xiA_max_tav_e1"),
            "xiA_max_tav_e01_hyb": st_dict("xiA_max_tav_e01_hyb"),
            "xi_max_had_1sig": st_dict("xi_max_had_1sig"),
            "n_bound_mad14": sum(1 for x in sub if x["st_mad14"] == "bound"),
            "n_infeas_mad14": sum(1 for x in sub if x["st_mad14"] == "infeasible"),
            "n_uncon_mad14": sum(1 for x in sub if x["st_mad14"] == "unconstrained"),
            "n_feas_mad14_cr90_H": sum(1 for x in sub if x["xiA_min_mad14"] <= x["xiA_max_cr_blr90_H"]),
            "n_feas_mad14_cr90": sum(1 for x in sub if x["xiA_min_mad14"] <= x["xiA_max_cr_blr90"]),
            "n_feas_mad14_cr90_mag": sum(1 for x in sub if x["xiA_min_mad14"] <= x["xiA_max_cr_blr90_mag"]),
            "n_feas_mad14_cr30": sum(1 for x in sub if x["xiA_min_mad14"] <= x["xiA_max_cr_blr30"]),
            "n_feas_mad14_tav1": sum(1 for x in sub if x["xiA_min_mad14"] <= x["xiA_max_tav_e1"]),
            "n_feas_mad14_had": sum(1 for x in sub if x["xiA_min_mad14"] <= x["xi_max_had_1sig"]),
        }
        summary[label] = s
        m = s["xiA_min_mad14"]
        m_str = f"med={m['med']:.2f} ({m['p16']:.2f}--{m['p84']:.2f})" if m["n_fin"] else "none"
        cr = s["xiA_max_cr_blr90"]
        cr_str = f"med={cr['med']:.1f} ({cr['p16']:.1f}--{cr['p84']:.1f})" if cr["n_fin"] else "inf"
        print(f"  {label:10s} (N={s['N']:3d}): MAD14 xi/A_min {m_str} [bound={s['n_bound_mad14']}, uncon={s['n_uncon_mad14']}, infeas={s['n_infeas_mad14']}] | CR90(H+HeII)={cr_str} | feas(H)={s['n_feas_mad14_cr90_H']}, (H+HeII)={s['n_feas_mad14_cr90']}, (+mag)={s['n_feas_mad14_cr90_mag']}, (CR30)={s['n_feas_mad14_cr30']}, (Tav1)={s['n_feas_mad14_tav1']}")

    # Notable sources
    print("  --- Notable sources (Rodrigues 2024) ---")
    for x in out:
        if x["association"] in ("3C 279", "S4 0954+65", "Mkn 421", "AP Librae", "PKS 2326-502", "PKS 2345-16", "TXS 1700+685"):
            print(f"    {x['association']:14s} ({x['blazar_class']:4s}) r/R_BLR={x['R_diss_over_R_BLR']:4.2f} f_cool={x['f_cool']:.3f}: MAD14>={x['xiA_min_mad14']:6.2f}, Edd>={x['xiA_min_edd']:5.2f}, CR90<={x['xiA_max_cr_blr90']:7.1f}, Tav1<={x['xiA_max_tav_e1']:6.1f}, had1s<={x['xi_max_had_1sig']:7.1f}")

    rr_a = np.array(r_blr_ratios)
    td_a = np.array(tdyn_ratios)
    meta = {
        "fsrq_r_over_R_BLR": {"min": float(rr_a.min()), "med": float(np.median(rr_a)), "max": float(rr_a.max()), "n_lt_1p15": int((rr_a < 1.15).sum())},
        "fsrq_tdyn_diss_over_blob": {"min": float(td_a.min()), "p16": float(np.percentile(td_a, 16)), "med": float(np.median(td_a)), "p84": float(np.percentile(td_a, 84)), "max": float(td_a.max())},
        "heII_at_r1p2_G15_ratio_to_H": float(abs(fz_he12) / abs(fz_h12)),
        "blr_quad_convergence": blr_quad_conv,
    }
    print(f"  [R2] FSRQ r/R_BLR: [{rr_a.min():.3f}, {rr_a.max():.3f}], med={np.median(rr_a):.3f}, n<1.15={(rr_a<1.15).sum()}/{len(rr_a)}; t_dyn_diss/t_dyn_blob: [{td_a.min():.2f}, {td_a.max():.2f}], p16={np.percentile(td_a,16):.2f}, med={np.median(td_a):.2f}, p84={np.percentile(td_a,84):.2f}")
    summary["_meta"] = meta
    with open(os.path.join(OUT_DIR, "rodrigues2024_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    return out, summary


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


def make_figures(abl_rows, gm_rows, kang_src, mc_env, rod_out):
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
    ax2.set_xlabel(r"Minimum electron Lorentz factor $\gamma_{\min}$")
    ax2.set_ylabel(r"$(\xi/A)_{\max}^{\rm CR}$")
    ax2.set_title(r"Sensitivity to $\gamma_{\min}$ ($\Gamma=15$, $r=0$, $t_{\rm var}=1$ d)")
    ax2.text(12, 22, "IR Torus (0.3 eV, KN):\nno deceleration\n($(\\xi/A)_{\\max}=\\infty$)", fontsize=7.5, color="C2", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="C2", alpha=0.85))
    ax2.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_kn_compton_rocket.png"))
    plt.close(fig)

    # Fig 2: Kang 2014 30 LSP blazars per-source bounds (sorted by Ineson IC lower bound)
    fig, ax = plt.subplots(figsize=(11.5, 5.2))
    ks = sorted(kang_src, key=lambda x: x["xiA_min_in_ic"])
    x = np.arange(len(ks))
    y_in = [r["xiA_min_in_ic"] if math.isfinite(r["xiA_min_in_ic"]) else 500.0 for r in ks]
    y_c1s = [r["xi_kang_1s"] if math.isfinite(r["xi_kang_1s"]) else 500.0 for r in ks]
    y_cons = [r["xiA_min_cons_fd01_fw20"] for r in ks]
    y_cr = [min(r["xiA_max_cr_blr_kn"], 2000.0) for r in ks]
    y_tav = [min(r["xiA_max_tav_e1"], 2000.0) for r in ks]
    ax.scatter(x, y_c1s, marker="x", c="gray", s=32, label="Kang (2014) 1-sided vs 2-sided $P_{151}$")
    ax.scatter(x, y_in, marker="^", c="C0", s=40, label=r"Lower: Ineson (2017) IC, 2-sided, $f_{\rm duty}=1$ (at 500 = $\infty$)")
    ax.scatter(x, y_cons, marker="v", c="C2", s=26, alpha=0.8, label="Lower: Extreme cons. ($f_W=20, f_{\\rm duty}=0.1$)")
    ax.plot(x, y_cr, "C3-o", ms=3, lw=1.2, alpha=0.85, label="Upper: KN Compton-rocket ($r=0.5R_{\\rm BLR}$)")
    ax.plot(x, y_tav, "C1--", lw=1.2, alpha=0.8, label=r"Upper: Tavecchio (2025) $\epsilon_e=\delta_{\rm nth}=1$")
    ax.axhline(31.0, color="purple", ls="-.", lw=1.1, label="Sikora (2016) avg $\\xi\\approx 31$")
    ax.axhline(1.0, color="k", ls=":", lw=1.0)
    ax.set_yscale("log")
    ax.set_ylim(0.5, 3000)
    ax.set_xticks(x)
    ax.set_xticklabels([r["source_name"] for r in ks], rotation=65, ha="right", fontsize=7)
    ax.set_ylabel(r"Comoving lepton-to-ion ratio $\xi/A$")
    ax.set_title("Kang et al. (2014) 30 LSP Blazars: Two-Sided Bounds on $\\xi/A$")
    ax.legend(fontsize=8, loc="upper left", ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_kang2014_per_source.png"))
    plt.close(fig)

    # Fig 3: Rodrigues 2024 324 blazars stratified distributions (FSRQ vs BL Lac)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for cls_lbl, pred, col in [
        ("FSRQ (241)", lambda r: r["blazar_class"] == "FSRQ", "C0"),
        ("LBL (38)", lambda r: r["blazar_class"] == "LBL", "C1"),
        ("IBL (22)", lambda r: r["blazar_class"] == "IBL", "C2"),
        ("HBL (17)", lambda r: r["blazar_class"] == "HBL", "C3"),
    ]:
        vals = [math.log10(r["xiA_min_mad14"]) for r in rod_out if pred(r) and math.isfinite(r["xiA_min_mad14"])]
        if vals:
            ax1.hist(vals, bins=np.linspace(0, 3.5, 22), histtype="step", lw=1.8, color=col, density=True, label=f"{cls_lbl} (n={len(vals)})")
    ax1.axvline(math.log10(31.0), color="purple", ls="-.", lw=1.2, label="Sikora (2016) $\\xi\\approx 31$")
    ax1.set_xlabel(r"$\log_{10}(\xi/A)_{\min}^{\rm MAD14}$ ($P_{\rm jet} \leq 14 L_{\rm disk}$)")
    ax1.set_ylabel("Density")
    ax1.set_title("MAD/BZ Lower Bounds (Rodrigues 2024, 324 Blazars)")
    ax1.legend(fontsize=8)

    fsrq = [r for r in rod_out if r["blazar_class"] == "FSRQ" and math.isfinite(r["xiA_min_mad14"]) and math.isfinite(r["xiA_max_cr_blr90"])]
    ax2.scatter([r["xiA_min_mad14"] for r in fsrq], [r["xiA_max_cr_blr90"] for r in fsrq],
                s=18, alpha=0.65, c="C0", label=r"FSRQs ($\theta_{\rm BLR}=90^\circ$ KN)")
    lim = [0.5, 1e4]
    ax2.plot(lim, lim, "k--", lw=1.2, label=r"Feasibility edge ($\xi_{\min}=\xi_{\max}$)")
    ax2.fill_between(lim, [0.5, 0.5], lim, color="crimson", alpha=0.07, label="Infeasible inside BLR")
    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlim(0.7, 2e3); ax2.set_ylim(0.5, 2e4)
    ax2.set_xlabel(r"Lower bound $(\xi/A)_{\min}^{\rm MAD14}$")
    ax2.set_ylabel(r"Upper bound $(\xi/A)_{\max}^{\rm CR}$ (Full KN)")
    ax2.set_title(r"Two-Sided FSRQ Window: MAD vs KN CR (H+He$\,$II)")
    ax2.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_rodrigues2024_windows.png"))
    plt.close(fig)

    # Fig 4: Spine-sheath polytope + Kang MC systematic envelope
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    labels = [f"{m['cal']}\nfd≥{m['f_duty_lo']}, fl≥{m['f_lobe_lo']}" for m in mc_env]
    yp = np.arange(len(mc_env))
    meds = [m["med_xiA"] for m in mc_env]
    lo16 = [m["med_xiA"] - m["xiA_16"] for m in mc_env]
    hi84 = [m["xiA_84"] - m["med_xiA"] for m in mc_env]
    lo05 = [m["med_xiA"] - m["xiA_05"] for m in mc_env]
    hi95 = [m["xiA_95"] - m["med_xiA"] for m in mc_env]
    ax1.errorbar(meds, yp, xerr=[lo05, hi95], fmt="none", ecolor="C0", alpha=0.4, lw=3, capsize=0, label="5–95%")
    ax1.errorbar(meds, yp, xerr=[lo16, hi84], fmt="o", color="C0", ecolor="C0", lw=1.8, capsize=4, label="16–84% (median)")
    ax1.axvline(31.0, color="purple", ls="-.", lw=1.2, label="Sikora (2016) $\\xi\\approx 31$")
    ax1.axvline(1.0, color="k", ls=":", lw=1.0)
    ax1.set_xscale("log")
    ax1.set_yticks(yp)
    ax1.set_yticklabels(labels, fontsize=7.5)
    ax1.set_xlabel(r"Cond. finite sample median $(\xi/A)_{\min}$ (Kang 2014, $N_{\rm MC}=50{,}000$)")
    ax1.set_title("Systematic Prior Envelope (Intermittency & Lobe Cal.)")
    ax1.legend(fontsize=8, loc="upper right")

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
    print(f"\nSaved 4 figures to {FIG_DIR}")


def main():
    t0 = time.time()
    bench = part1_benchmarks()
    abl_rows, gm_rows = part2_kn_compton_rocket_study()
    kang_src, mc_conv, mc_env = part3_kang2014_analysis()
    rod_out, rod_sum = part4_rodrigues2024_analysis()
    sp = part5_spine_sheath_polytope()
    make_figures(abl_rows, gm_rows, kang_src, mc_env, rod_out)
    with open(os.path.join(OUT_DIR, "benchmarks.json"), "w") as f:
        json.dump(bench, f, indent=2)
    print(f"\nTOTAL RUNTIME: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    main()
