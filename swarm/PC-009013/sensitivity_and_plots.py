#!/usr/bin/env python3
"""
sensitivity_and_plots.py — Additional referee-proofing sensitivity analyses & plots for PC-009013:
  1. Channel P2 sensitivity sweep over MAH slope alpha_mah in {0.50, 0.70, 0.90},
     orbital circularity eta_circ in {0.2, 0.5}, and subhalo dress model (infall vs phanes_capped).
  2. Direct large-scale radial bias-ratio check on EIGER Table 2 & ASPIRE Table 14 (r_p >= 0.56).
  3. Exact deduplicated combined likelihood: ASPIRE+EIGER clustering/counts + non-overlapping ALMA hosts.
  4. Publication-grade summary figures saved in submission/PC-009013/figures/.
"""
import os
import math
import json
import numpy as np
import pandas as pd
from scipy import optimize, stats, integrate
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import cosmology_pbh as cp
import mixture_inference as mi

BASE_DIR = os.path.dirname(__file__)
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def run_p2_sensitivity():
    """Sweep MAH slope, orbital circularity, dress model, and CMB accretion model for Channel P2."""
    z_obs = 6.60
    t_obs = cp.cosmic_age_Myr(z_obs)
    M_h_obs = 10.0**12.3
    f_cdm_m = cp.OMEGA_CDM / cp.OMEGA_M
    f_duty_obs = 0.004

    def get_M_eff(Ms, alpha_mah, eta_circ, dress_mode):
        zs = np.linspace(z_obs + 0.1, 30.0, 200)
        M_eff = M_h_obs * math.exp(-alpha_mah * (30.0 - z_obs))
        for zm in zs:
            dt_avail = t_obs - cp.cosmic_age_Myr(zm)
            Mp = M_h_obs * math.exp(-alpha_mah * (zm - z_obs))
            if dress_mode == "infall":
                M_sub = cp.pbh_dressed_halo_mass_infall(Ms, zm)
            elif dress_mode == "phanes_capped":
                if Ms <= 1e4:
                    M_sub = min(Mp, cp.phanes_seed_halo_mass(Ms, z_target=zm))
                else:
                    M_sub = min(Mp, cp.pbh_dressed_halo_mass_infall(Ms, zm) * 10.0)
            else:
                M_sub = Ms
            if cp.boylan_kolchin_t_df_Myr(M_sub, Mp, zm, eta_circ=eta_circ) <= dt_avail and Mp > M_eff:
                M_eff = Mp
        return min(M_eff, M_h_obs)

    configs = [
        ("Baseline (alpha=0.70, eta=0.5, infall, disk)",        0.70, 0.5, "infall",        "disk_halo"),
        ("Shallow MAH (alpha=0.50, eta=0.5, infall, disk)",     0.50, 0.5, "infall",        "disk_halo"),
        ("Steep MAH (alpha=0.90, eta=0.5, infall, disk)",       0.90, 0.5, "infall",        "disk_halo"),
        ("Radial orbits (alpha=0.70, eta=0.2, infall, disk)",   0.70, 0.2, "infall",        "disk_halo"),
        ("PHANES-boosted dress (alpha=0.70, eta=0.5, disk)",    0.70, 0.5, "phanes_capped", "disk_halo"),
        ("Spherical+halo CMB (alpha=0.70, eta=0.5, infall)",    0.70, 0.5, "infall",        "spherical_halo"),
    ]
    masses = [1e3, 1e4, 1e5, 1e6, 1e7, 1e8]
    out = {}
    for name, am, ec, dm, cmb in configs:
        out[name] = {}
        for Ms in masses:
            f_max = float(cp.f_pbh_cmb_accretion_limit(Ms, cmb))
            M_eff = get_M_eff(Ms, am, ec, dm)
            p_core = 1.0 - math.exp(-f_max * f_cdm_m * (M_eff / Ms))
            out[name][f"1e{int(round(math.log10(Ms)))}"] = {
                "p_cap_core": p_core,
                "f_QSO_P2_max_fduty0.1": min(1.0, (0.1 / f_duty_obs) * p_core),
                "f_QSO_P2_max_fduty1.0": min(1.0, (1.0 / f_duty_obs) * p_core),
            }
    return out


def run_direct_radial_bias_ratio(lps):
    """
    Direct large-scale bias-ratio fit b_QG / b_g = chi_QG(r_p) / chi_GG(r_p) on
    two-halo scales (r_p >= 0.56 h^-1 cMpc) from EIGER Table 2 and ASPIRE Table 14.
    """
    df_e = pd.read_csv(os.path.join(DATA_DIR, "eiger_clustering_eilers2024.csv"), comment="#")
    df_a = pd.read_csv(os.path.join(DATA_DIR, "aspire_clustering_huang2026.csv"), comment="#")

    # EIGER bins >= 0.56 h^-1 cMpc (indices 4, 5, 6, 7)
    sub_e = df_e[df_e["R_min_hMpc"] >= 0.55]
    # Joint inverse-variance fit for ratio R = chi_QG / chi_GG accounting for errors on both chi_QG and chi_GG:
    # var(chi_QG - R*chi_GG) = err_QG^2 + R^2 * err_GG^2
    def chi2_e(R):
        num = (sub_e["chi_QG"].values - R * sub_e["chi_GG"].values)**2
        den = sub_e["err_chi_QG"].values**2 + (R * sub_e["err_chi_GG"].values)**2
        return float(np.sum(num / den))
    res_e = optimize.minimize_scalar(chi2_e, bounds=(0.5, 25.0), method="bounded")
    Re_bf, c2_e = float(res_e.x), float(res_e.fun)
    Re_lo = optimize.brentq(lambda r: chi2_e(r) - (c2_e + 1.0), 0.5, Re_bf)
    Re_hi = optimize.brentq(lambda r: chi2_e(r) - (c2_e + 1.0), Re_bf, 25.0)

    # ASPIRE bins >= 0.57 h^-1 cMpc (indices 4, 5, 6, 7)
    sub_a = df_a[df_a["rp_min_hMpc"] >= 0.55]
    sig_qg_a = 0.5 * (sub_a["err_chi_QG_hi"].values + sub_a["err_chi_QG_lo"].values)
    sig_gg_a = 0.5 * (sub_a["err_chi_GG_hi"].values + sub_a["err_chi_GG_lo"].values)
    def chi2_a(R):
        num = (sub_a["chi_QG"].values - R * sub_a["chi_GG"].values)**2
        den = sig_qg_a**2 + (R * sig_gg_a)**2
        return float(np.sum(num / den))
    res_a = optimize.minimize_scalar(chi2_a, bounds=(0.5, 25.0), method="bounded")
    Ra_bf, c2_a = float(res_a.x), float(res_a.fun)
    Ra_lo = optimize.brentq(lambda r: chi2_a(r) - (c2_a + 1.0), 0.5, Ra_bf)
    Ra_hi = optimize.brentq(lambda r: chi2_a(r) - (c2_a + 1.0), Ra_bf, 25.0)

    _, bg_e = cp.halo_cumul_n_and_bias(10.55, 6.25, lps, model="tinker")
    _, bg_a = cp.halo_cumul_n_and_bias(10.55, 6.60, lps, model="tinker")
    return {
        "EIGER_2halo_ratio_bQ_bg": [Re_bf, Re_bf - Re_lo, Re_hi - Re_bf],
        "EIGER_2halo_bQ_direct": [Re_bf * bg_e, (Re_bf - Re_lo) * bg_e, (Re_hi - Re_bf) * bg_e],
        "EIGER_chi2_4bins": c2_e,
        "ASPIRE_2halo_ratio_bQ_bg": [Ra_bf, Ra_bf - Ra_lo, Ra_hi - Ra_bf],
        "ASPIRE_2halo_bQ_direct": [Ra_bf * bg_a, (Ra_bf - Ra_lo) * bg_a, (Ra_hi - Ra_bf) * bg_a],
        "ASPIRE_chi2_4bins": c2_a,
    }


def run_deduplicated_combined_p1_bound(lps):
    """
    Combine independent (1) ASPIRE 24-field counts + EIGER FLAMINGO bias WITH
    (2) ALMA Neeleman+2021 host M_dyn sample strictly DEDUPLICATED of any quasar
    appearing in ASPIRE or EIGER — including exact Pan-STARRS P-name -> J-name aliases
    verified against Neeleman+2021 Table 1 coordinates & Wang+2026 Table 1!
    """
    # Exact Pan-STARRS P-name to J2000 coordinate aliases in Neeleman+2021 (2102.05679 Table 1):
    #   P036+03 = J0226+0302 (z=6.54, M_BH=3.7e9)
    #   P167-13 = J1110-1329 (z=6.51, M_BH=0.30-0.38e9)
    #   P231-20 = J1526-2050 (z=6.59, M_BH=4.1e9)
    #   P323+12 = J2132+1217 (z=6.59, M_BH=1.12-1.13e9)
    PANSTARRS_TO_JNAME = {
        "P036+03": "J0226+0302",
        "P167-13": "J1110-1329",
        "P231-20": "J1526-2050",
        "P323+12": "J2132+1217",
        "P007+04": "J0028+0457",
        "P009-10": "J0038-1025",
        "P183+05": "J1212+0505",
        "P308-21": "J2032-2114",
        "P359-06": "J2356-0622",
    }

    df_f = pd.read_csv(os.path.join(DATA_DIR, "quasar_field_counts.csv"), comment="#")
    df_h = pd.read_csv(os.path.join(DATA_DIR, "hosts_alma_jwst.csv"), comment="#")
    clust_names = set(df_f["field"].values)
    df_alma = df_h[df_h["sample"] == "ALMA_N21"].copy()
    df_alma["canonical_jname"] = df_alma["name"].map(lambda s: PANSTARRS_TO_JNAME.get(s, s))
    overlap_mask = df_alma["canonical_jname"].isin(clust_names)
    overlap = sorted(
        f"{n} (={cj})" if n != cj else n
        for n, cj in zip(df_alma.loc[overlap_mask, "name"], df_alma.loc[overlap_mask, "canonical_jname"])
    )
    df_alma_indep = df_alma[~overlap_mask].copy()
    df_alma_indep["log_ratio"] = np.log10(0.1 * df_alma_indep["M_BH_1e9"] / df_alma_indep["M_host_1e10"])

    # Compute ALMA independent profile likelihood on the same 101-point f_grid
    f_grid = np.linspace(0.0, 0.98, 101)
    log_r = df_alma_indep["log_ratio"].values
    flags = df_alma_indep["host_limit_flag"].values

    def alma_ll_grid(mu_P, sig_P=0.35):
        out = np.zeros_like(f_grid)
        x0 = [-1.45, 0.45]
        for idx, f in enumerate(f_grid):
            def neg_ll(p):
                muA, sigA = p
                tot = 0.0
                for lr, fl in zip(log_r, flags):
                    if fl == "det":
                        pA = stats.norm.pdf(lr, muA, sigA)
                        pP = stats.norm.pdf(lr, mu_P, sig_P)
                    else:
                        pA = stats.norm.cdf(lr, muA, sigA)
                        pP = stats.norm.cdf(lr, mu_P, sig_P)
                    tot += math.log(max((1.0 - f) * pA + f * pP, 1e-300))
                return -tot
            res = optimize.minimize(neg_ll, x0, bounds=[(-3.0, 0.0), (0.15, 1.0)], method="L-BFGS-B")
            x0 = list(res.x)
            out[idx] = -float(res.fun)
        return out

    # Also compute exact clustering+counts profile on same f_grid for Poisson b_P=1 (fduty<=1 and <=0.1)
    # and PHANES 1e10 (fduty<=1 and <=0.1)
    N_asp = df_f[df_f["survey"] == "ASPIRE"]["N_gal"].values.astype(int)
    df_asp = pd.read_csv(os.path.join(DATA_DIR, "aspire_clustering_huang2026.csv"), comment="#")
    N_bg = float(df_asp["DQDR"].sum()) / 24.0
    _, b_g_asp = cp.halo_cumul_n_and_bias(10.55, 6.60, lps, model="tinker")
    _, b_Q_asp = cp.halo_cumul_n_and_bias(12.13, 6.60, lps, model="tinker")
    chi_tot = float(df_asp["DQDG"].sum() / df_asp["DQDR"].sum()) - 1.0
    xi_cyl = chi_tot / (b_Q_asp * b_g_asp)
    chi_gg_tot = float(df_asp["DGDG"].sum() / df_asp["DRDR"].sum()) - 1.0
    sig_P = math.sqrt(math.log(1.0 + max(chi_gg_tot * 0.25, b_g_asp**2 * xi_cyl * 0.15)))
    _, b_e_med = cp.halo_cumul_n_and_bias(12.43, 6.25, lps, model="tinker")
    _, b_e_hi = cp.halo_cumul_n_and_bias(12.43 + 0.13, 6.25, lps, model="tinker")
    _, b_e_lo = cp.halo_cumul_n_and_bias(12.43 - 0.15, 6.25, lps, model="tinker")
    b_e_sh, b_e_sl = b_e_hi - b_e_med, b_e_med - b_e_lo

    def clust_ll_grid(bP_a, bP_e, fd_max):
        mu_P = N_bg * (1.0 + bP_a * b_g_asp * xi_cyl)
        pP = mi.poisson_lognormal_pmf(N_asp, mu_P, sig_P, n_gh=80)
        out = np.zeros_like(f_grid)
        x0 = [b_Q_asp, 0.9, 1.0]
        for idx, f in enumerate(f_grid):
            _, bA_max_a = cp.max_halo_bias_at_density(max((1.0 - f) * 2.65e-9 / fd_max, 1e-18), 6.60, lps, "tinker")
            _, bA_max_e = cp.max_halo_bias_at_density(max((1.0 - f) * 0.23e-9 / fd_max, 1e-18), 6.25, lps, "tinker")
            def neg_ll_a(p):
                bA, sigA, ccal = p
                muA = ccal * N_bg * (1.0 + bA * b_g_asp * xi_cyl)
                pA = mi.poisson_lognormal_pmf(N_asp, muA, sigA, n_gh=80)
                return -(float(np.sum(np.log(np.maximum((1.0 - f) * pA + f * pP, 1e-300)))) - 0.5 * ((ccal - 1.0) / 0.15)**2)
            x0_clip = [min(max(x0[0], bP_a), bA_max_a), x0[1], x0[2]]
            res = optimize.minimize(neg_ll_a, x0_clip,
                                    bounds=[(bP_a, bA_max_a), (0.15, 1.8), (0.6, 1.4)], method="L-BFGS-B")
            x0 = list(res.x)
            bA_opt_e = min(bA_max_e, max(bP_e, (b_e_med - f * bP_e) / max(1.0 - f, 1e-9)))
            bQG_e = (1.0 - f) * bA_opt_e + f * bP_e
            sig_e = b_e_sh if bQG_e >= b_e_med else b_e_sl
            out[idx] = -float(res.fun) - 0.5 * ((bQG_e - b_e_med) / sig_e)**2
        return out

    def summarize(ll_arr):
        ll_max = float(np.max(ll_arr))
        imax = int(np.argmax(ll_arr))
        dll = ll_arr - ll_max
        post = np.exp(dll)
        post /= np.trapezoid(post, f_grid)
        cdf = np.concatenate([[0.0], integrate.cumulative_trapezoid(post, f_grid)])
        f95_b = float(np.interp(0.95, cdf, f_grid))
        f95_p = 1.0
        for j in range(imax, len(f_grid) - 1):
            if dll[j] >= -1.9207 and dll[j + 1] < -1.9207:
                f95_p = float(f_grid[j] + ((-1.9207 - dll[j]) / (dll[j + 1] - dll[j])) * (f_grid[j + 1] - f_grid[j]))
                break
        return {"f_best": float(f_grid[imax]), "f95_bayes": f95_b, "f95_profile_3.84": f95_p, "dll": dll.tolist()}

    _, b10_a = cp.hmf_and_bias(1e10, 6.60, lps, "tinker")
    _, b10_e = cp.hmf_and_bias(1e10, 6.25, lps, "tinker")

    ll_c_pois_1 = clust_ll_grid(1.0, 1.0, 1.0)
    ll_c_pois_01 = clust_ll_grid(1.0, 1.0, 0.1)
    ll_c_ph10_1 = clust_ll_grid(b10_a, b10_e, 1.0)
    ll_c_ph10_01 = clust_ll_grid(b10_a, b10_e, 0.1)
    ll_alma_s0 = alma_ll_grid(-0.70, 0.35)
    ll_alma_sm1 = alma_ll_grid(-0.10, 0.35)

    return {
        "overlapping_quasars_removed_from_ALMA": overlap,
        "N_ALMA_independent": int(len(df_alma_indep)),
        "f_grid": f_grid.tolist(),
        "ALMA_indep_PHANES_s0": summarize(ll_alma_s0),
        "ALMA_indep_PHANES_sm1": summarize(ll_alma_sm1),
        "Combined_Poisson_fduty1.0_plus_ALMA_s0": summarize(ll_c_pois_1 + ll_alma_s0),
        "Combined_Poisson_fduty0.1_plus_ALMA_s0": summarize(ll_c_pois_01 + ll_alma_s0),
        "Combined_PHANES1e10_fduty1.0_plus_ALMA_s0": summarize(ll_c_ph10_1 + ll_alma_s0),
        "Combined_PHANES1e10_fduty0.1_plus_ALMA_s0": summarize(ll_c_ph10_01 + ll_alma_s0),
        "Combined_Poisson_fduty1.0_plus_ALMA_sm1": summarize(ll_c_pois_1 + ll_alma_sm1),
        "curves": {
            "clust_pois_1": (ll_c_pois_1 - np.max(ll_c_pois_1)).tolist(),
            "clust_pois_01": (ll_c_pois_01 - np.max(ll_c_pois_01)).tolist(),
            "clust_ph10_1": (ll_c_ph10_1 - np.max(ll_c_ph10_1)).tolist(),
            "alma_s0": (ll_alma_s0 - np.max(ll_alma_s0)).tolist(),
            "comb_pois_1_s0": ((ll_c_pois_1 + ll_alma_s0) - np.max(ll_c_pois_1 + ll_alma_s0)).tolist(),
            "comb_ph10_01_s0": ((ll_c_ph10_01 + ll_alma_s0) - np.max(ll_c_ph10_01 + ll_alma_s0)).tolist(),
        },
    }


def make_figures(comb, p2_rows, r5):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Figure 1: Profile likelihood curves for f_QSO^{P1}
    fg = np.array(comb["f_grid"])
    c = comb["curves"]
    fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=160)
    ax.plot(fg, -2.0 * np.array(c["clust_ph10_1"]), "--", lw=1.8, label=r"ASPIRE+EIGER ($10^{10} M_\odot$ PHANES, $f_{\rm duty}\leq 1$)")
    ax.plot(fg, -2.0 * np.array(c["clust_pois_1"]), "-", lw=2.0, label=r"ASPIRE+EIGER (Poisson $b_P=1$, $f_{\rm duty}\leq 1$)")
    ax.plot(fg, -2.0 * np.array(c["clust_pois_01"]), "-.", lw=1.8, label=r"ASPIRE+EIGER (Poisson $b_P=1$, $f_{\rm duty}\leq 0.1$)")
    ax.plot(fg, -2.0 * np.array(c["alma_s0"]), ":", lw=2.0, label=rf"ALMA $M_{{\rm dyn}}$ indep. ($N={comb['N_ALMA_independent']}$, PHANES $s=0$)")
    ax.plot(fg, -2.0 * np.array(c["comb_pois_1_s0"]), "-", lw=2.5, color="black", label=r"Combined: Clust+Counts ($f_{\rm duty}\leq 1$) + ALMA")
    ax.axhline(3.841, color="crimson", ls="--", lw=1.2, label=r"95% CL ($\Delta(-2\ln\mathcal{L}) = 3.84$)")
    ax.set_xlim(0.0, 0.70)
    ax.set_ylim(0.0, 14.0)
    ax.set_xlabel(r"Primordial-seeded luminous $z\simeq 6$--$6.6$ quasar fraction $f_{\rm QSO}^{\rm P1}$")
    ax.set_ylabel(r"$-2\,\Delta\ln\mathcal{L}$")
    ax.set_title(r"Channel P1 (Isolated/Seed-Halo PBH) Constraints from Real $z\simeq 6$--$6.6$ Data")
    ax.legend(fontsize=8.2, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_channel_p1_profile_likelihood.png"))
    plt.close(fig)

    # Figure 2: Channel P2 closure across seed mass M_s (3 tiers: Single-branch, EPS multi-branch, No-DF Full-halo)
    Ms = np.array([10.0**r["log10_Ms"] for r in p2_rows])
    f_eq_eps = np.array([r["f_QSO_P2_max_equal_fduty_EPS_disk"] for r in p2_rows])
    f_01_eps = np.array([r["f_QSO_P2_max_fduty0.1_EPS_disk"] for r in p2_rows])
    f_10_eps = np.array([r["f_QSO_P2_max_fduty1.0_EPS_disk"] for r in p2_rows])
    f_10_1b = np.array([r["f_QSO_P2_max_fduty1.0_core_disk"] for r in p2_rows])
    f_full = np.array([r["f_QSO_P2_max_fduty1.0_full_disk"] for r in p2_rows])
    f_hub = np.array([r["f_QSO_P2_max_fduty1.0_full_hubble"] for r in p2_rows])

    fig, ax = plt.subplots(figsize=(7.2, 4.7), dpi=160)
    ax.loglog(Ms, f_full, "--", lw=1.6, color="tab:blue", label=r"No-DF full-halo ($f_{\rm duty}^{\rm P2}=1$, Edd. CMB)")
    ax.loglog(Ms, f_hub, ":", lw=1.8, color="tab:orange", label=r"No-DF full-halo ($f_{\rm duty}^{\rm P2}=1$, Hubble CMB)")
    ax.loglog(Ms, f_10_eps, "o-", lw=2.3, color="black", label=r"EPS multi-branch DF ($f_{\rm duty}^{\rm P2}=1.0$, disk+halo CMB)")
    ax.loglog(Ms, f_01_eps, "s-", lw=1.8, color="tab:green", label=r"EPS multi-branch DF ($f_{\rm duty}^{\rm P2}=0.1$, disk+halo CMB)")
    ax.loglog(Ms, f_10_1b, "v--", lw=1.5, color="crimson", label=r"Single main-branch DF ($f_{\rm duty}^{\rm P2}=1.0$, disk+halo CMB)")
    ax.loglog(Ms, f_eq_eps, "^:", lw=1.6, color="tab:purple", label=r"EPS multi-branch DF ($f_{\rm duty}^{\rm P2}=f_{\rm duty}^{\rm obs}=0.004$)")
    ax.axvspan(1e3, 1e9, color="orange", alpha=0.09, label=r"Gaussian COBE/FIRAS $\mu$-excluded ($A=0.03$)")
    ax.set_xlim(1e2, 1e9)
    ax.set_ylim(5e-7, 3.0)
    ax.set_xlabel(r"Primordial black hole seed mass $M_s\;[M_\odot]$")
    ax.set_ylabel(r"Upper bound on embedded PBH quasar fraction $f_{\rm QSO}^{\rm P2}$")
    ax.set_title(r"Channel P2 Closure: Captured PBHs inside $10^{12.3}\,M_\odot$ Quasar Halos ($z=6.6$)")
    ax.legend(fontsize=7.4, loc="lower left", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_channel_p2_closure.png"))
    plt.close(fig)

    # Figure 3: Multi-observable discriminant N_QSO^{3sigma} vs f (PBH vs DCBH)
    labels = [
        ("4_Host_Metallicity_Z_z6_7",       r"Host $Z$ ($z=6$--$7$)"),
        ("3_Host_MBH_Mstar_z6",             r"Host $M_{\rm BH}/M_*$"),
        ("2_FieldCount_Distribution_PNgal", r"Full $P(N_{\rm gal})$ counts"),
        ("1_CrossCorr_Bias_bQG_PoissonPBH", r"Mean cross-bias $b_{\rm QG}$ ($b_P=1$)"),
        ("5_Slope_dlnRatio_dlnMh",          r"Slope $d\ln(M_{\rm BH}/M_*)/d\ln M_h$"),
    ]
    f_pts = [0.10, 0.25, 0.50, 1.00]
    fig, ax = plt.subplots(figsize=(7.0, 4.5), dpi=160)
    for key, lab in labels:
        ns = [r5[key]["vs_DCBH"][f"f={f:.2f}"]["N_QSO_3sigma"] for f in f_pts]
        ax.semilogy(f_pts, ns, "o-", lw=2.0, label=lab)
    ns_auto_wide = [r5["6_AutoMinusCross_ClusteredPBH_xieff2.1"]["N_QSO_3sigma_wide_area_by_f"][f"f={f:.2f}"] for f in f_pts]
    ns_auto_deep = [r5["6_AutoMinusCross_ClusteredPBH_xieff2.1"]["N_QSO_3sigma_fixed_area_deep_by_f"][f"f={f:.2f}"] for f in f_pts]
    ax.semilogy(f_pts, ns_auto_wide, "d-", lw=1.6, color="dimgray", label=r"Auto$-$Cross $\Delta\xi_{\rm QQ}$ (wide-area, $\propto f^{-4}$)")
    ax.semilogy(f_pts, ns_auto_deep, "d--", lw=1.4, color="silver", label=r"Auto$-$Cross $\Delta\xi_{\rm QQ}$ (fixed-area deep, $\propto f^{-2}$)")
    ax.axhline(25, color="teal", ls=":", lw=1.2, label=r"Current JWST ASPIRE ($N=25$)")
    ax.set_xlabel(r"Primordial-seeded quasar fraction $f_{\rm QSO}^{\rm PBH}$")
    ax.set_ylabel(r"Minimum sample size $N_{\rm QSO}^{3\sigma}$ (vs. DCBH heavy seeds)")
    ax.set_title(r"Discriminant Power Across Deep Quasar & Host Observables ($z\simeq 6$--$7$)")
    ax.legend(fontsize=7.6, loc="upper right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_discriminant_sample_sizes.png"))
    plt.close(fig)


if __name__ == "__main__":
    lps = cp.LinearPowerSpectrum(n_k=2400)
    with open(os.path.join(BASE_DIR, "results_summary.json")) as fp:
        base_res = json.load(fp)
    p2_sens = run_p2_sensitivity()
    rad_ratio = run_direct_radial_bias_ratio(lps)
    comb = run_deduplicated_combined_p1_bound(lps)
    make_figures(comb, base_res["result3_channel_p2_closure"], base_res["result5_discriminant_matrix"])

    out = {
        "channel_p2_sensitivity": p2_sens,
        "direct_2halo_bias_ratio": rad_ratio,
        "deduplicated_combined_p1": {k: v for k, v in comb.items() if k not in ("f_grid", "curves")},
    }
    with open(os.path.join(BASE_DIR, "sensitivity_summary.json"), "w") as fp:
        json.dump(out, fp, indent=2)
    print(json.dumps(out, indent=2))
