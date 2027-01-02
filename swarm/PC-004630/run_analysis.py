#!/usr/bin/env python3
"""
Master reproducible analysis script for PC-004630:
"Reconciling holographic-QCD and GPD extractions of the proton gluon gravitational
form factors with lattice QCD"

Runs all benchmarks, convergence tables (ODE, MCMC, z-expansion k_max=2..6),
multi-model Bayesian MCMC fits in a common MSbar(mu = 2.0 GeV) convention,
pairwise Mahalanobis tension matrices, and the 4-way systematic uncertainty budget
over 0 <= -t <= 2 GeV^2.

Usage:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_analysis.py
"""

from __future__ import annotations
import json
import os
import time
import numpy as np
from scipy.optimize import minimize

from evolution import (
    evolved_wilson_from_2gev,
    evolution_matrix_n2,
    run_self_tests as run_evolution_tests,
)
from models import (
    MN,
    MV,
    MPI_HACKETT,
    MPI_PHYS,
    HBARC_FM,
    xi_lightfront,
    eta_holographic,
    multipole_ff,
    multipole_deriv_at_0,
    z_variable,
    zexp_ff,
    zexp_ff_anchored,
    zexp_deriv_at_0,
    gluon_radii_fm,
    total_proton_radii_fm,
    dsig_lo_gpd,
    dsig_nlo_gpd,
    dsig_hqcd,
    cusp_modulation_factor,
)
from bayesian import run_ensemble_mcmc, mahalanobis_tension

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_PATH = os.path.join(HERE, "data", "experimental_jpsi.json")
OUT_PATH = os.path.join(HERE, "results_summary.json")

# Evaluation grid in spacelike momentum transfer -t [GeV^2]
T_GRID = np.array([0.0, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00], dtype=float)
# Well-conditioned non-redundant pivot sets for multivariate Mahalanobis comparisons:
# - T_MAHAL: 3-point span [0.0, 0.5, 1.5] GeV^2 (forward + mid + high |t|)
# - T_MAHAL_NF: 2-point finite-|t| span [0.5, 1.5] GeV^2 (strictly full rank even for 2-param multipoles!)
T_MAHAL = np.array([0.0, 0.50, 1.50], dtype=float)
T_MAHAL_NF = np.array([0.50, 1.50], dtype=float)


def load_data() -> dict:
    with open(DATA_PATH, "r", encoding="utf-8") as f:
        return json.load(f)


def build_exp_arrays(raw: dict, datasets: tuple[str, ...] = ("gluex_2023", "clas12_2026")):
    """Build combined differential cross section arrays with dataset IDs and exact kinematics."""
    mt_l, eg_l, y_l, stat_l, syst_l, dsid_l = [], [], [], [], [], []
    ds_map = {"gluex_2023": 0, "clas12_2026": 1}
    for name in datasets:
        for row in raw[name]["differential"]:
            mt_l.append(row["mt"])
            eg_l.append(row["Eg"])
            y_l.append(row["dsig_dt"])
            stat_l.append(row["stat"])
            syst_l.append(row["syst"])
            dsid_l.append(ds_map[name])
    mt = np.array(mt_l, dtype=float)
    eg = np.array(eg_l, dtype=float)
    y = np.array(y_l, dtype=float)
    stat = np.array(stat_l, dtype=float)
    syst = np.array(syst_l, dtype=float)
    dsid = np.array(dsid_l, dtype=int)
    xi = xi_lightfront(eg, mt)
    eta = eta_holographic(eg, mt)
    return {
        "mt": mt, "eg": eg, "y": y, "stat": stat, "syst": syst,
        "tot_err": np.hypot(stat, syst), "dsid": dsid, "xi": xi, "eta": eta,
    }


def hackett_lattice_curves(
    raw: dict,
    t_grid: np.ndarray,
    n_mc: int = 8000,
    seed: int = 101,
    zexp_corr_override: dict[str, tuple[float, float, float]] | None = None,
) -> dict:
    """
    Construct posterior ensembles of Hackett et al. (2310.08484) lattice GFFs
    at MSbar(mu=2 GeV) for both dipole and z-expansion (k_max=2) parametrizations.

    Explicitly documented correlation assumptions (because Hackett et al. 2310.08484
    Table I and Supp. Table tab:fitparams publish marginal means and errors only,
    without parameter correlation matrices or cross-GFF covariances):
      1. z-expansion (a0, a1, a2): unless overridden via zexp_corr_override,
         assumes rho01 = rho(a0, a1) = 0 and rho02 = rho(a0, a2) = 0, and solves
         algebraically for rho12 = rho(a1, a2) so Var(a0 + a1*z0 + a2*z0^2) matches
         Table I's sigma(F(0)), clipped to [-0.95, 0.95] (giving raw rho12 = -0.9796
         clipped to -0.9500 for Dg, -0.8857 for Ag, +0.0049 for Aq, -0.9041 for Dq).
      2. Dipole (alpha, Lambda): assumes rho(alpha, Lambda) = 0.
      3. Cross-GFF: Ag, Aq, Dg, Dq are sampled independently (Cov(Ag, Dg) = 0, etc.).
    See Stage 6a2 (hackett_correlation_sensitivity) for the full envelope across all
    admissible PSD correlation matrices consistent with Hackett's published errors.
    """
    rng = np.random.default_rng(seed)
    h = raw["lattice_hackett_2024"]
    z_g = z_variable(t_grid, mpi=MPI_HACKETT, t_max_opt=2.0)
    z0 = float(z_variable(0.0, mpi=MPI_HACKETT, t_max_opt=2.0))
    out = {}

    from models import dz_dt_at_0
    dz0 = dz_dt_at_0(mpi=MPI_HACKETT, t_max_opt=2.0)

    for key in ("Ag", "Aq", "Dg", "Dq"):
        # 1. Dipole ensemble (assumes rho(alpha, Lambda) = 0; exact dF/dt|_{t=0} = 2*alpha / Lambda^2)
        dp = h["dipole"][key]
        alp = rng.normal(dp["alpha"], dp["alpha_err"], size=n_mc)
        lam = np.clip(rng.normal(dp["Lambda"], dp["Lambda_err"], size=n_mc), 0.15, 10.0)
        vals_dp = alp[:, None] / (1.0 + t_grid[None, :] / (lam[:, None] ** 2)) ** 2
        dF_dt0_dp = 2.0 * alp / (lam ** 2)

        # 2. z-expansion ensemble (default: assumes rho01=rho02=0 and solves rho12 from Table I sigma(F(0)))
        zp = h["z_expansion_kmax2"][key]
        a0_m, a0_s = zp["a0"]
        a1_m, a1_s = zp["a1"]
        a2_m, a2_s = zp["a2"]
        f0_m, f0_s = zp["F0_tableI"]
        var_indep = a0_s**2 + (z0 * a1_s) ** 2 + (z0**2 * a2_s) ** 2
        denom = 2.0 * (z0**3) * a1_s * a2_s
        rho12_raw = float((f0_s**2 - var_indep) / denom)
        if zexp_corr_override is not None and key in zexp_corr_override:
            rho01, rho02, rho12 = (float(v) for v in zexp_corr_override[key])
        else:
            rho01, rho02 = 0.0, 0.0
            rho12 = float(np.clip(rho12_raw, -0.95, 0.95))
        cov_z = np.array([
            [a0_s**2, rho01 * a0_s * a1_s, rho02 * a0_s * a2_s],
            [rho01 * a0_s * a1_s, a1_s**2, rho12 * a1_s * a2_s],
            [rho02 * a0_s * a2_s, rho12 * a1_s * a2_s, a2_s**2],
        ])
        coeffs = rng.multivariate_normal([a0_m, a1_m, a2_m], cov_z, size=n_mc)
        vals_z = coeffs[:, 0:1] + coeffs[:, 1:2] * z_g[None, :] + coeffs[:, 2:3] * (z_g[None, :] ** 2)
        dF_dt0_z = (coeffs[:, 1] + 2.0 * coeffs[:, 2] * z0) * dz0

        out[key] = {
            "dipole_samples": vals_dp,
            "dipole_dF_dt0": dF_dt0_dp,
            "zexp_samples": vals_z,
            "zexp_dF_dt0": dF_dt0_z,
            "dipole_mean": np.mean(vals_dp, axis=0),
            "dipole_std": np.std(vals_dp, axis=0),
            "zexp_mean": np.mean(vals_z, axis=0),
            "zexp_std": np.std(vals_z, axis=0),
            "zexp_cov": np.cov(vals_z, rowvar=False),
            "dipole_cov": np.cov(vals_dp, rowvar=False),
            "zexp_assumed_corr": {"rho01": rho01, "rho02": rho02, "rho12": rho12, "rho12_unclipped_if_00": rho12_raw},
            "dipole_assumed_rho_alpha_Lambda": 0.0,
            "zexp_rho12_calibrated": rho12,
            "zexp_F0_check": [float(np.mean(vals_z[:, 0])), float(np.std(vals_z[:, 0])), f0_m, f0_s],
        }
    return out


# =====================================================================
# Stage 1: Exact literature & limiting-case benchmarks
# =====================================================================
def run_benchmarks(raw: dict) -> dict:
    bench = {}
    bench["evolution"] = run_evolution_tests()

    # Benchmark 2: Exact CLAS12 Table III reproduction on verbatim Table VI data (21 pts)
    c12 = build_exp_arrays(raw, ("clas12_2026",))
    mask = c12["xi"] > 0.4
    eg_m, mt_m, y_m, stat_m = c12["eg"][mask], c12["mt"][mask], c12["y"][mask], c12["stat"][mask]

    def chi2_c12_lo(p):
        mA, Cg0, mC = p
        Ag = multipole_ff(mt_m, 0.414, mA, 3)
        Cg = multipole_ff(mt_m, Cg0, mC, 3)
        pred = dsig_lo_gpd(eg_m, mt_m, Ag, Cg, alpha_s=0.3, conformal_factor=1.0)
        return float(np.sum(((pred - y_m) / stat_m) ** 2) + ((mC - 0.91) / 0.10) ** 2)

    r_lo = minimize(chi2_c12_lo, [2.1, -1.3, 0.9], bounds=[(0.5, 5.0), (-5.0, 2.0), (0.3, 3.0)])
    # Numerical Hessian for parameter uncertainties
    eps = np.array([1e-4, 1e-4, 1e-4])
    H = np.zeros((3, 3))
    f0 = chi2_c12_lo(r_lo.x)
    for i in range(3):
        for j in range(i, 3):
            ei = np.zeros(3); ei[i] = eps[i]
            ej = np.zeros(3); ej[j] = eps[j]
            if i == j:
                H[i, i] = (chi2_c12_lo(r_lo.x + ei) - 2 * f0 + chi2_c12_lo(r_lo.x - ei)) / (eps[i] ** 2)
            else:
                v = (chi2_c12_lo(r_lo.x + ei + ej) - chi2_c12_lo(r_lo.x + ei - ej)
                     - chi2_c12_lo(r_lo.x - ei + ej) + chi2_c12_lo(r_lo.x - ei - ej)) / (4 * eps[i] * eps[j])
                H[i, j] = H[j, i] = v
    cov_lo = 2.0 * np.linalg.inv(H)
    err_lo = np.sqrt(np.diag(cov_lo))
    ndf_lo = int(np.sum(mask)) - 2  # 16 data + 1 Gaussian prior - 3 params = 14
    bench["clas12_tableIII_LO_GPD"] = {
        "n_pts_xi_gt_0.4": int(np.sum(mask)),
        "reproduced": {
            "mA": [float(r_lo.x[0]), float(err_lo[0])],
            "Cg0": [float(r_lo.x[1]), float(err_lo[1])],
            "mC": [float(r_lo.x[2]), float(err_lo[2])],
            "chi2_ndf": float(r_lo.fun / ndf_lo),
        },
        "published_2602_22128": raw["clas12_2026"]["published_table_iii_benchmarks"]["LO_GPD_CLAS12_only"],
    }

    # Benchmark 3: CLAS12 hQCD (mz22 with Ne=2.549 and free Ne; mz19 with optimal scale)
    eg_all, mt_all, y_all, stat_all = c12["eg"], c12["mt"], c12["y"], c12["stat"]
    def chi2_c12_hqcd(p):
        mA, Cg0, mC, ne = p
        Ag = multipole_ff(mt_all, 0.414, mA, 3)
        Cg = multipole_ff(mt_all, Cg0, mC, 3)
        pred = dsig_hqcd(eg_all, mt_all, Ag, Cg, Ag0=0.414, norm_ne=ne, variant="mz22")
        return float(np.sum(((pred - y_all) / stat_all) ** 2) + ((mC - 1.12) / 0.21) ** 2)

    r_hq = minimize(chi2_c12_hqcd, [1.64, -0.38, 1.12, 2.55], bounds=[(0.5, 4.0), (-3.0, 1.0), (0.3, 3.0), (0.5, 8.0)])
    bench["clas12_tableIII_hQCD_mz22_freeNe"] = {
        "n_pts": len(eg_all),
        "mA": float(r_hq.x[0]), "Cg0": float(r_hq.x[1]), "mC": float(r_hq.x[2]), "Ne": float(r_hq.x[3]),
        "chi2_ndf": float(r_hq.fun / (len(eg_all) - 3)),
        "published_2602_22128": raw["clas12_2026"]["published_table_iii_benchmarks"]["hQCD_CLAS12_only"],
    }

    # Benchmark 4: Hackett Table I exact z-expansion forward-limit check
    lat = hackett_lattice_curves(raw, T_GRID, n_mc=4000, seed=101)
    bench["hackett_tableI_zexp_check"] = {k: lat[k]["zexp_F0_check"] for k in ("Ag", "Aq", "Dg", "Dq")}

    # Benchmark 5: Zero-C_g and zero-quark-coupling limiting cases of NLO GPD
    # Verify that setting cq_eff=0, cg_eff = alpha_s * 5/4 recovers exact conformal LO GPD identically!
    Ag_test = multipole_ff(mt_m, 0.414, 1.5, 2)
    Cg_test = multipole_ff(mt_m, -0.5, 1.0, 3)
    dsig_lo_conf = dsig_lo_gpd(eg_m, mt_m, Ag_test, Cg_test, alpha_s=0.3, conformal_factor=5.0 / 4.0)
    dsig_nlo_lim, _, _ = dsig_nlo_gpd(
        eg_m, mt_m, Ag_test, Cg_test, np.zeros_like(Ag_test), np.zeros_like(Cg_test),
        c_eff=np.array([0.0, 0.3 * 5.0 / 4.0]),
    )
    bench["nlo_reduces_to_lo_conformal_max_rel_err"] = float(np.max(np.abs(dsig_nlo_lim - dsig_lo_conf) / dsig_lo_conf))

    # Benchmark 6: Verify symmetric distinct-pair DE-MC draw (half=16, 200k draws)
    rng_sym = np.random.default_rng(2027)
    half_chk, n_chk = 16, 200_000
    i1_chk = rng_sym.integers(0, half_chk, size=n_chk)
    i2_chk = (i1_chk + rng_sym.integers(1, half_chk, size=n_chk)) % half_chk
    cnt_chk = np.zeros((half_chk, half_chk), dtype=int)
    np.add.at(cnt_chk, (i1_chk, i2_chk), 1)
    exp_cnt = n_chk / (half_chk * (half_chk - 1))
    off_mask = ~np.eye(half_chk, dtype=bool)
    chi2_sym = float(np.sum((cnt_chk[off_mask] - exp_cnt) ** 2 / exp_cnt))
    bench["demc_pair_symmetry_check"] = {
        "half": half_chk,
        "n_draws": n_chk,
        "n_self_pairs": int(np.sum(np.diag(cnt_chk))),
        "uniformity_chi2_per_dof": chi2_sym / (half_chk * (half_chk - 1) - 1),
        "max_pair_asymmetry_rel": float(np.max(np.abs(cnt_chk - cnt_chk.T)[off_mask]) / exp_cnt),
    }
    return bench


# =====================================================================
# Posterior summary helper (evaluates Ag(t), Dg(t), radii on T_GRID & T_MAHAL)
# =====================================================================
def summarize_gff_posterior(
    Ag_grid: np.ndarray,
    Dg_grid: np.ndarray,
    dAg_dt0: np.ndarray,
    Ag0: np.ndarray,
    Dg0: np.ndarray,
    dAq_dt0: np.ndarray | None = None,
    Dq0: np.ndarray | None = None,
) -> dict:
    """Compute quantiles, means, stds, and Mahalanobis covariance on T_GRID and T_MAHAL."""
    idx_m = [int(np.argmin(np.abs(T_GRID - tv))) for tv in T_MAHAL]
    Cg0 = Dg0 / 4.0
    # Gluon mass and scalar radii
    rm2_g = (6.0 / Ag0) * (dAg_dt0 - Cg0 / (MN**2))
    rs2_g = (6.0 / Ag0) * (dAg_dt0 - 3.0 * Cg0 / (MN**2))
    rm_g = HBARC_FM * np.sqrt(np.maximum(rm2_g, 0.0))
    rs_g = HBARC_FM * np.sqrt(np.maximum(rs2_g, 0.0))

    def qstats(arr):
        return {
            "mean": float(np.mean(arr)),
            "std": float(np.std(arr)),
            "median": float(np.median(arr)),
            "q16": float(np.percentile(arr, 16)),
            "q84": float(np.percentile(arr, 84)),
        }

    # Joint vector [Ag(T_MAHAL), Dg(T_MAHAL)] for well-conditioned multivariate Mahalanobis tension
    joint_m = np.concatenate([Ag_grid[:, idx_m], Dg_grid[:, idx_m]], axis=1)
    # Non-forward 2-point subset (-t = 0.5, 1.5 GeV^2): strictly full-rank for 2-param multipoles!
    idx_nf = [int(np.argmin(np.abs(T_GRID - tv))) for tv in T_MAHAL_NF]
    joint_nf = np.concatenate([Ag_grid[:, idx_nf], Dg_grid[:, idx_nf]], axis=1)

    res = {
        "t_grid": [float(v) for v in T_GRID],
        "Ag_mean": [float(v) for v in np.mean(Ag_grid, axis=0)],
        "Ag_std": [float(v) for v in np.std(Ag_grid, axis=0)],
        "Ag_q16": [float(v) for v in np.percentile(Ag_grid, 16, axis=0)],
        "Ag_q50": [float(v) for v in np.percentile(Ag_grid, 50, axis=0)],
        "Ag_q84": [float(v) for v in np.percentile(Ag_grid, 84, axis=0)],
        "Dg_mean": [float(v) for v in np.mean(Dg_grid, axis=0)],
        "Dg_std": [float(v) for v in np.std(Dg_grid, axis=0)],
        "Dg_q16": [float(v) for v in np.percentile(Dg_grid, 16, axis=0)],
        "Dg_q50": [float(v) for v in np.percentile(Dg_grid, 50, axis=0)],
        "Dg_q84": [float(v) for v in np.percentile(Dg_grid, 84, axis=0)],
        "rm_g_fm": qstats(rm_g),
        "rs_g_fm": qstats(rs_g),
        "D_g_negative_prob": float(np.mean(Dg0 < 0.0)),
        "_mahal_mu": np.mean(joint_m, axis=0),
        "_mahal_cov": np.cov(joint_m, rowvar=False),
        "_mahal_nf_mu": np.mean(joint_nf, axis=0),
        "_mahal_nf_cov": np.cov(joint_nf, rowvar=False),
        "_Ag_mahal_mu": np.mean(Ag_grid[:, idx_m], axis=0),
        "_Ag_mahal_cov": np.cov(Ag_grid[:, idx_m], rowvar=False),
        "_Dg_mahal_mu": np.mean(Dg_grid[:, idx_m], axis=0),
        "_Dg_mahal_cov": np.cov(Dg_grid[:, idx_m], rowvar=False),
        "_Dg_nf_mu": np.mean(Dg_grid[:, idx_nf], axis=0),
        "_Dg_nf_cov": np.cov(Dg_grid[:, idx_nf], rowvar=False),
    }
    if dAq_dt0 is not None and Dq0 is not None:
        Ctot0 = (Dg0 + Dq0) / 4.0
        rm2_p = 6.0 * (dAg_dt0 + dAq_dt0) - 6.0 * Ctot0 / (MN**2)
        rs2_p = 6.0 * (dAg_dt0 + dAq_dt0) - 18.0 * Ctot0 / (MN**2)
        res["rm_proton_fm"] = qstats(HBARC_FM * np.sqrt(np.maximum(rm2_p, 0.0)))
        res["rs_proton_fm"] = qstats(HBARC_FM * np.sqrt(np.maximum(rs2_p, 0.0)))
    return res


# =====================================================================
# Stage 2: Unified Bayesian MCMC Fits in MSbar(mu = 2.0 GeV)
# =====================================================================
def run_multipole_fit(
    exp: dict,
    model_type: str,            # "LO_GPD", "LO_GPD_conf", "NLO_GPD", "hQCD_fixed", "hQCD_marg", "hQCD_mz19_marg"
    anchor: tuple[float, float],  # (Ag0_mean, Ag0_err) at MSbar mu=2 GeV
    pA: int = 2,                # 2 (dipole) or 3 (tripole)
    pC: int = 3,                # 3 (tripole) or 2 (dipole)
    xi_min: float = 0.45,
    mu_f: float = 1.5,
    nf: int = 3,
    th_err_dsig: float = 0.0,   # fractional theory error on dsig/dt (0.0 = exp only; 0.60 ~ 40% CFF error)
    use_corr_norm: bool = True, # marginalize over GlueX (19.5%) and CLAS12 (11.1%) scale nuisances
    include_cusp: bool = False,
    include_Bg: bool = False,
    joint_hackett_shape: dict | None = None,  # optional Hackett finite-t lattice likelihood
    n_walkers: int = 32,
    n_chains: int = 4,
    n_burn: int = 1800,
    n_steps: int = 2500,
    seed: int = 42,
) -> dict:
    """Run converged affine-invariant MCMC for a specified reaction model, anchor, and multipole form."""
    if model_type.startswith("hQCD"):
        mask = np.ones(len(exp["mt"]), dtype=bool)
    else:
        mask = exp["xi"] > xi_min

    mt = exp["mt"][mask]
    eg = exp["eg"][mask]
    y = exp["y"][mask]
    stat = exp["stat"][mask]
    syst = exp["syst"][mask]
    dsid = exp["dsid"][mask]
    # When correlated normalization nuisances are included:
    # - GlueX syst in HEPData does NOT include the 19.5% overall norm, so point error is hypot(stat, syst).
    # - CLAS12 Table VI syst ALREADY includes the 11.13% overall norm, so remove 11.13% in quadrature to avoid double counting!
    if use_corr_norm:
        clas_pt_syst = np.sqrt(np.maximum(syst**2 - (0.1113 * y) ** 2, 0.0))
        pt_err = np.where(dsid == 0, np.hypot(stat, syst), np.hypot(stat, clas_pt_syst))
    else:
        pt_err = np.hypot(stat, syst)

    sig2_data = pt_err**2 + (th_err_dsig * y) ** 2
    n_pts = int(len(mt))

    c_eff = evolved_wilson_from_2gev(mu_f=mu_f, mu0=2.0, mc=1.5, as_ref=0.303, nf=nf, order="NLO")
    Ag0_m, Ag0_s = anchor

    # Parameter packing:
    # Base gluon params: [Ag0, mA, Cg0, mC]
    # + if NLO_GPD: [mAq, Cq0, mCq] (with Aq0 = 1 - Ag0 via momentum sum rule, and Hackett/ETMC-anchored priors!)
    # + if hQCD_marg or hQCD_mz19_marg: [norm_ne]
    # + if use_corr_norm: [n_gluex, n_clas12]
    # + if include_cusp: [c_cusp1, c_cusp2]
    # + if include_Bg: [Bg0]
    names = ["Ag0", "mA", "Cg0", "mC"]
    x0 = [Ag0_m, (2.00 if model_type == "NLO_GPD" else 1.45) if pA == 2 else (2.55 if model_type == "NLO_GPD" else 1.85), -0.35, 1.25]
    bounds = [(0.15, 0.75), (0.60, 4.0), (-3.5, 1.5), (0.45, 3.5)]

    is_nlo = (model_type == "NLO_GPD")
    if is_nlo:
        names += ["mAq", "Cq0", "mCq"]
        x0 += [1.48 if pA == 2 else 1.85, -0.32, 1.05]
        bounds += [(0.50, 4.0), (-2.0, 1.0), (0.35, 3.5)]

    is_hqcd_marg = model_type in ("hQCD_marg", "hQCD_mz19_marg")
    if is_hqcd_marg:
        names += ["norm_ne"]
        if model_type == "hQCD_mz19_marg":
            x0 += [24.4]
            bounds += [(5.0, 60.0)]
        else:
            x0 += [2.55]
            bounds += [(0.5, 8.0)]

    if use_corr_norm:
        names += ["n_gluex", "n_clas12"]
        x0 += [1.0, 1.0]
        bounds += [(0.4, 1.8), (0.5, 1.6)]

    if include_cusp:
        names += ["c_cusp1", "c_cusp2"]
        x0 += [0.0, 0.0]
        bounds += [(-0.5, 0.5), (-0.5, 0.5)]

    if include_Bg:
        names += ["Bg0"]
        x0 += [0.047]
        bounds += [(-0.5, 0.5)]

    idx_map = {n: i for i, n in enumerate(names)}

    # Optional Hackett finite-t shape + Dg likelihood (evaluated on 4 independent low-|t| points: 0.25, 0.57, 1.0, 1.75)
    # Wait: if joint_hackett_shape is provided, we pass precomputed (t_lat, Ag_lat, Ag_cov, Dg_lat, Dg_cov, Aq_lat, Aq_cov, Dq_lat, Dq_cov)
    if joint_hackett_shape is not None:
        t_lat = joint_hackett_shape["t_lat"]
        Ag_l_mu, Ag_l_icov = joint_hackett_shape["Ag_mu"], joint_hackett_shape["Ag_icov"]
        Dg_l_mu, Dg_l_icov = joint_hackett_shape["Dg_mu"], joint_hackett_shape["Dg_icov"]
        Aq_l_mu, Aq_l_icov = joint_hackett_shape["Aq_mu"], joint_hackett_shape["Aq_icov"]
        Dq_l_mu, Dq_l_icov = joint_hackett_shape["Dq_mu"], joint_hackett_shape["Dq_icov"]
        rescale_Ag_to_anchor = joint_hackett_shape.get("rescale_shape_only", False)
        rescale_Aq_shape = joint_hackett_shape.get("rescale_Aq_shape_only", rescale_Ag_to_anchor)
        use_anchor_prior = joint_hackett_shape.get("use_anchor_prior", rescale_Ag_to_anchor)
    else:
        use_anchor_prior = True

    # Precompute kinematics for fast vectorized batch log_prob
    xi_arr = xi_lightfront(eg, mt)
    eta_arr = eta_holographic(eg, mt)
    t_arr = -mt
    s_arr = MN**2 + 2.0 * MN * eg
    pref_gpd = (
        0.389379372e6
        * ((1.0 / 137.035999084) * (2.0 / 3.0) ** 2) / (4.0 * (s_arr - MN**2) ** 2)
        * (16.0 * np.pi) ** 2 / (3.0 * MV**3)
        * (1.0952 / (4.0 * np.pi))
    )
    ftilde_mz22 = ((s_arr - MN**2) / 2.0) ** 4 * 8.0 / (64.0 * np.pi * (s_arr - MN**2) ** 2)
    if model_type == "hQCD_mz19_marg":
        from models import _F_mz19, E2_EM
        base_mz19 = E2_EM / (64.0 * np.pi * (s_arr - MN**2) ** 2) * _F_mz19(s_arr, t_arr, MV, MN) * (2.0 * mt + 8.0 * MN**2) / (4.0 * MN**2)

    W_arr = np.sqrt(s_arr)
    f_cusp1 = np.exp(-np.abs(W_arr - 4.1513) / 0.08)
    f_cusp2 = np.exp(-np.abs(W_arr - 4.2933) / 0.08)

    def log_prob_batch(X: np.ndarray) -> np.ndarray:
        K = X.shape[0]
        Ag0 = X[:, 0]
        mA = X[:, 1]
        Cg0 = X[:, 2]
        mC = X[:, 3]

        # Priors (avoid double-counting Ag0 or quark GFFs when joint_hackett_shape supplies them!)
        lp = -0.5 * ((Ag0 - Ag0_m) / Ag0_s) ** 2 if use_anchor_prior else np.zeros(K, dtype=float)

        Ag_t = Ag0[:, None] / (1.0 + mt[None, :] / (mA[:, None] ** 2)) ** pA
        Cg_t = Cg0[:, None] / (1.0 + mt[None, :] / (mC[:, None] ** 2)) ** pC
        if include_Bg:
            Bg0 = X[:, idx_map["Bg0"]]
            lp += -0.5 * ((Bg0 - 0.047) / 0.1338) ** 2  # ETMC 2026 Table IX continuum prior
            Bg_t = Bg0[:, None] / (1.0 + mt[None, :] / (mA[:, None] ** 2)) ** pA
        else:
            Bg_t = 0.0

        if model_type in ("LO_GPD", "LO_GPD_conf"):
            cf = 1.0 if model_type == "LO_GPD" else 1.25
            H = (2.0 * cf / (xi_arr[None, :] ** 2)) * (Ag_t + 4.0 * (xi_arr[None, :] ** 2) * Cg_t)
            E = (2.0 * cf / (xi_arr[None, :] ** 2)) * (Bg_t - 4.0 * (xi_arr[None, :] ** 2) * Cg_t)
            G2 = (1.0 - xi_arr[None, :] ** 2) * (H + E) ** 2 - 2.0 * E * (H + E) + (1.0 - t_arr[None, :] / (4.0 * MN**2)) * E**2
            pred = pref_gpd[None, :] * (0.3**2) * G2
        elif is_nlo:
            mAq = X[:, idx_map["mAq"]]
            Cq0 = X[:, idx_map["Cq0"]]
            mCq = X[:, idx_map["mCq"]]
            Aq0 = 1.0 - Ag0
            # Apply Hackett-anchored quark GFF priors ONLY when not already supplied by joint_hackett_shape!
            if joint_hackett_shape is None:
                mAq_pr = 1.477 if pA == 2 else 1.809
                mCq_pr = 0.99 if pC == 3 else 0.81
                lp += -0.5 * ((mAq - mAq_pr) / (0.15 * mAq_pr)) ** 2
                lp += -0.5 * ((Cq0 - (-0.325)) / 0.15) ** 2
                lp += -0.5 * ((mCq - mCq_pr) / (0.25 * mCq_pr)) ** 2

            Aq_t = Aq0[:, None] / (1.0 + mt[None, :] / (mAq[:, None] ** 2)) ** pA
            Cq_t = Cq0[:, None] / (1.0 + mt[None, :] / (mCq[:, None] ** 2)) ** pC
            Hq = (2.0 / (xi_arr[None, :] ** 2)) * (Aq_t + 4.0 * (xi_arr[None, :] ** 2) * Cq_t)
            Hg = (2.0 / (xi_arr[None, :] ** 2)) * (Ag_t + 4.0 * (xi_arr[None, :] ** 2) * Cg_t)
            Eq = (2.0 / (xi_arr[None, :] ** 2)) * (-4.0 * (xi_arr[None, :] ** 2) * Cq_t)
            Eg_f = (2.0 / (xi_arr[None, :] ** 2)) * (Bg_t - 4.0 * (xi_arr[None, :] ** 2) * Cg_t)
            H_eff = c_eff[0] * Hq + c_eff[1] * Hg
            E_eff = c_eff[0] * Eq + c_eff[1] * Eg_f
            # Enforce physical perturbative branch: net spin-nonflip amplitude H_eff + E_eff > 0
            # across all data points (excludes the disconnected unphysical perturbative-breakdown
            # sign-flip mode at mA ~ 0.70-0.85 GeV where NLO quark overwhelms LO gluon).
            lp = np.where(np.all((H_eff + E_eff) > 0.0, axis=1), lp, -np.inf)
            G2 = (1.0 - xi_arr[None, :] ** 2) * (H_eff + E_eff) ** 2 - 2.0 * E_eff * (H_eff + E_eff) + (1.0 - t_arr[None, :] / (4.0 * MN**2)) * E_eff**2
            pred = pref_gpd[None, :] * G2
        elif model_type == "hQCD_fixed":
            comb = (Ag_t + 4.0 * (eta_arr[None, :] ** 2) * Cg_t) / Ag0[:, None]
            pred = (2.549**2) * ftilde_mz22[None, :] * (comb**2)
        elif model_type == "hQCD_marg":
            ne = X[:, idx_map["norm_ne"]]
            comb = (Ag_t + 4.0 * (eta_arr[None, :] ** 2) * Cg_t) / Ag0[:, None]
            pred = (ne[:, None] ** 2) * ftilde_mz22[None, :] * (comb**2)
        elif model_type == "hQCD_mz19_marg":
            ne = X[:, idx_map["norm_ne"]]
            comb = (Ag_t + 4.0 * (eta_arr[None, :] ** 2) * Cg_t) / Ag0[:, None]
            pred = (ne[:, None] ** 2) * base_mz19[None, :] * (comb**2)
        else:
            raise ValueError(model_type)

        if include_cusp:
            c1 = X[:, idx_map["c_cusp1"]]
            c2 = X[:, idx_map["c_cusp2"]]
            lp += -0.5 * ((c1 / 0.15) ** 2 + (c2 / 0.15) ** 2)
            pred = pred * (1.0 + c1[:, None] * f_cusp1[None, :] + c2[:, None] * f_cusp2[None, :]) ** 2

        if use_corr_norm:
            ng = X[:, idx_map["n_gluex"]]
            nc = X[:, idx_map["n_clas12"]]
            lp += -0.5 * (((ng - 1.0) / 0.195) ** 2 + ((nc - 1.0) / 0.1113) ** 2)
            scale_vec = np.where(dsid[None, :] == 0, ng[:, None], nc[:, None])
            pred = pred * scale_vec

        chi2_exp = np.sum(((pred - y[None, :]) ** 2) / sig2_data[None, :], axis=1)
        lp = lp - 0.5 * chi2_exp

        if joint_hackett_shape is not None:
            Ag_l = Ag0[:, None] / (1.0 + t_lat[None, :] / (mA[:, None] ** 2)) ** pA
            if rescale_Ag_to_anchor:
                # Compare normalized shape A_g(t)/A_g(0) to Hackett shape (removes single-ensemble A_g(0) bias!)
                dAg = (Ag_l / Ag0[:, None]) - Ag_l_mu[None, :]
            else:
                dAg = Ag_l - Ag_l_mu[None, :]
            Dg_l = 4.0 * Cg0[:, None] / (1.0 + t_lat[None, :] / (mC[:, None] ** 2)) ** pC
            dDg = Dg_l - Dg_l_mu[None, :]
            lp -= 0.5 * np.einsum("ki,ij,kj->k", dAg, Ag_l_icov, dAg)
            lp -= 0.5 * np.einsum("ki,ij,kj->k", dDg, Dg_l_icov, dDg)
            if is_nlo:
                Aq0 = 1.0 - Ag0
                mAq = X[:, idx_map["mAq"]]
                Cq0 = X[:, idx_map["Cq0"]]
                mCq = X[:, idx_map["mCq"]]
                Aq_l = Aq0[:, None] / (1.0 + t_lat[None, :] / (mAq[:, None] ** 2)) ** pA
                dAq = (Aq_l / Aq0[:, None]) - Aq_l_mu[None, :] if rescale_Aq_shape else (Aq_l - Aq_l_mu[None, :])
                Dq_l = 4.0 * Cq0[:, None] / (1.0 + t_lat[None, :] / (mCq[:, None] ** 2)) ** pC
                dDq = Dq_l - Dq_l_mu[None, :]
                lp -= 0.5 * np.einsum("ki,ij,kj->k", dAq, Aq_l_icov, dAq)
                lp -= 0.5 * np.einsum("ki,ij,kj->k", dDq, Dq_l_icov, dDq)

        return lp

    # Also supply secondary-valley seed for GPD fits (large-|Cg|, moderate-mC valley of quadratic G^2)
    extra_centers = None
    if model_type in ("LO_GPD", "LO_GPD_conf", "NLO_GPD") and joint_hackett_shape is None:
        x_alt1 = list(x0)
        x_alt1[1] = 2.05 if pA == 2 else 2.65
        x_alt1[2] = -0.22
        x_alt1[3] = 1.60
        x_alt2 = list(x0)
        x_alt2[1] = 2.05 if pA == 2 else 2.65
        x_alt2[2] = -1.20
        x_alt2[3] = 1.00
        extra_centers = [np.array(x_alt1, dtype=float), np.array(x_alt2, dtype=float)]

    mc = run_ensemble_mcmc(
        log_prob_batch, np.array(x0, dtype=float), bounds,
        n_walkers=n_walkers, n_chains=n_chains, n_burn=n_burn, n_steps=n_steps, seed=seed,
        init_scale=0.05, extra_init_centers=extra_centers,
    )
    S = mc["samples"]
    # Evaluate MAP chi2 on experimental data alone
    p_map = mc["map"]
    # Compute chi2_exp at MAP
    def eval_exp_chi2(p_vec):
        Ag0, mA, Cg0, mC = p_vec[0], p_vec[1], p_vec[2], p_vec[3]
        Ag_t = multipole_ff(mt, Ag0, mA, pA)
        Cg_t = multipole_ff(mt, Cg0, mC, pC)
        Bg_t = multipole_ff(mt, p_vec[idx_map["Bg0"]], mA, pA) if include_Bg else 0.0
        if model_type in ("LO_GPD", "LO_GPD_conf"):
            pred = dsig_lo_gpd(eg, mt, Ag_t, Cg_t, Bg_t=Bg_t, alpha_s=0.3, conformal_factor=(1.0 if model_type == "LO_GPD" else 1.25))
        elif is_nlo:
            Aq_t = multipole_ff(mt, 1.0 - Ag0, p_vec[idx_map["mAq"]], pA)
            Cq_t = multipole_ff(mt, p_vec[idx_map["Cq0"]], p_vec[idx_map["mCq"]], pC)
            pred, _, _ = dsig_nlo_gpd(eg, mt, Ag_t, Cg_t, Aq_t, Cq_t, Bg_2gev=Bg_t, c_eff=c_eff)
        elif model_type == "hQCD_fixed":
            pred = dsig_hqcd(eg, mt, Ag_t, Cg_t, Ag0, norm_ne=2.549, variant="mz22")
        elif model_type == "hQCD_marg":
            pred = dsig_hqcd(eg, mt, Ag_t, Cg_t, Ag0, norm_ne=p_vec[idx_map["norm_ne"]], variant="mz22")
        else:
            pred = dsig_hqcd(eg, mt, Ag_t, Cg_t, Ag0, norm_ne=p_vec[idx_map["norm_ne"]], variant="mz19")
        if include_cusp:
            pred = pred * cusp_modulation_factor(eg, p_vec[idx_map["c_cusp1"]], p_vec[idx_map["c_cusp2"]])
        if use_corr_norm:
            pred = pred * np.where(dsid == 0, p_vec[idx_map["n_gluex"]], p_vec[idx_map["n_clas12"]])
        return float(np.sum(((pred - y) ** 2) / sig2_data))

    chi2_map = eval_exp_chi2(p_map)
    # Thin to 8000 samples for fast grid evaluation
    stride = max(1, len(S) // 8000)
    St = S[::stride]
    Ag_grid = St[:, 0:1] / (1.0 + T_GRID[None, :] / (St[:, 1:2] ** 2)) ** pA
    Dg_grid = 4.0 * St[:, 2:3] / (1.0 + T_GRID[None, :] / (St[:, 3:4] ** 2)) ** pC
    dAg_dt0 = pA * St[:, 0] / (St[:, 1] ** 2)
    dAq_dt0 = (pA * (1.0 - St[:, 0]) / (St[:, idx_map["mAq"]] ** 2)) if is_nlo else None
    Dq0 = (4.0 * St[:, idx_map["Cq0"]]) if is_nlo else None

    summary = summarize_gff_posterior(Ag_grid, Dg_grid, dAg_dt0, St[:, 0], 4.0 * St[:, 2], dAq_dt0, Dq0)
    param_stats = {}
    for i, nm in enumerate(names):
        param_stats[nm] = {
            "mean": float(np.mean(S[:, i])),
            "std": float(np.std(S[:, i])),
            "median": float(np.median(S[:, i])),
            "q16": float(np.percentile(S[:, i], 16)),
            "q84": float(np.percentile(S[:, i], 84)),
            "map": float(p_map[i]),
        }
    return {
        "model": model_type,
        "pA": pA, "pC": pC, "xi_min": xi_min, "mu_f": mu_f, "nf": nf,
        "th_err_dsig": th_err_dsig, "anchor": list(anchor),
        "n_pts": n_pts, "n_params": len(names),
        "chi2_exp_map": chi2_map,
        "chi2_exp_per_pt": chi2_map / max(n_pts, 1),
        "bic_approx": chi2_map + len(names) * float(np.log(max(n_pts, 2))),
        "diagnostics": mc["diagnostics"],
        "params": param_stats,
        "gff": summary,
    }


def run_zexp_fit(
    exp: dict,
    model_type: str,            # "NLO_GPD" or "hQCD_marg"
    anchor: tuple[float, float],
    k_max: int = 3,
    mpi_cut: float = MPI_HACKETT,
    prior_sigma_z: float = 3.0, # Gaussian analyticity prior |a_k / F(0)| ~ O(prior_sigma_z) (Hill-Paz)
    xi_min: float = 0.45,
    mu_f: float = 1.5,
    th_err_dsig: float = 0.30,
    enforce_monotone_Ag: bool = False,
    n_walkers: int = 36,
    n_chains: int = 4,
    n_burn: int = 1800,
    n_steps: int = 2500,
    seed: int = 77,
) -> dict:
    """
    Model-independent conformal z-expansion fit at common MSbar(mu=2 GeV) for k_max = 2, 3, 4, 5, 6.
      A_g(t) = A_g(0) + sum_{k=1}^{k_max} a_k (z(t)^k - z(0)^k)
      C_g(t) = C_g(0) + sum_{k=1}^{k_max} c_k (z(t)^k - z(0)^k)
    with bounded analyticity priors a_k ~ N(0, (prior_sigma_z * A_g(0))^2) and
    c_k ~ N(0, (prior_sigma_z * 0.8)^2), positivity A_g(t) > 0 on [0, 2] GeV^2,
    and optional monotonicity A_g(t_i) >= A_g(t_{i+1}) on T_GRID (diagnostic check).
    """
    mask = np.ones(len(exp["mt"]), dtype=bool) if model_type.startswith("hQCD") else (exp["xi"] > xi_min)
    mt = exp["mt"][mask]
    eg = exp["eg"][mask]
    y = exp["y"][mask]
    stat = exp["stat"][mask]
    syst = exp["syst"][mask]
    dsid = exp["dsid"][mask]
    clas_pt_syst = np.sqrt(np.maximum(syst**2 - (0.1113 * y) ** 2, 0.0))
    pt_err = np.where(dsid == 0, np.hypot(stat, syst), np.hypot(stat, clas_pt_syst))
    sig2_data = pt_err**2 + (th_err_dsig * y) ** 2
    n_pts = int(len(mt))

    c_eff = evolved_wilson_from_2gev(mu_f=mu_f, mu0=2.0, mc=1.5, as_ref=0.303, nf=3, order="NLO")
    Ag0_m, Ag0_s = anchor

    z_data = z_variable(mt, mpi=mpi_cut, t_max_opt=2.0)
    z0 = float(z_variable(0.0, mpi=mpi_cut, t_max_opt=2.0))
    z_grid = z_variable(T_GRID, mpi=mpi_cut, t_max_opt=2.0)
    # Basis matrices B[k-1, i] = z(t_i)^k - z(0)^k
    B_data = np.array([z_data**k - z0**k for k in range(1, k_max + 1)], dtype=float)  # (k_max, n_pts)
    B_grid = np.array([z_grid**k - z0**k for k in range(1, k_max + 1)], dtype=float)  # (k_max, n_grid)

    xi_arr = xi_lightfront(eg, mt)
    eta_arr = eta_holographic(eg, mt)
    t_arr = -mt
    s_arr = MN**2 + 2.0 * MN * eg
    pref_gpd = (
        0.389379372e6
        * ((1.0 / 137.035999084) * (2.0 / 3.0) ** 2) / (4.0 * (s_arr - MN**2) ** 2)
        * (16.0 * np.pi) ** 2 / (3.0 * MV**3)
        * (1.0952 / (4.0 * np.pi))
    )
    ftilde_mz22 = ((s_arr - MN**2) / 2.0) ** 4 * 8.0 / (64.0 * np.pi * (s_arr - MN**2) ** 2)

    # Fixed central quark GFF from Hackett dipole (scaled to Aq0 = 1 - Ag0) for clean isolation of gluon z-expansion convergence
    Aq_shape_data = 1.0 / (1.0 + mt / (1.477**2)) ** 2
    Cq_data = -0.325 / (1.0 + mt / (0.99**2)) ** 3

    # Parameters: [Ag0, a_1..a_kmax, Cg0, c_1..c_kmax, (norm_ne if hQCD), n_gluex, n_clas12]
    is_hqcd = model_type.startswith("hQCD")
    # Initialize near Hackett z-exp values: a1 ~ -0.65, a2 ~ -0.09, Cg0 ~ -0.5, c1 ~ +0.55, c2 ~ -1.3
    a_init = [-0.25] + [0.0] * (k_max - 1)
    c_init = [0.35] + [0.0] * (k_max - 1)
    x0 = [Ag0_m] + a_init + [-0.50] + c_init + ([2.55] if is_hqcd else []) + [1.0, 1.0]
    bounds = (
        [(0.15, 0.75)]
        + [(-5.0, 5.0)] * k_max
        + [(-3.0, 1.5)]
        + [(-10.0, 10.0)] * k_max
        + ([(0.5, 8.0)] if is_hqcd else [])
        + [(0.4, 1.8), (0.5, 1.6)]
    )
    ndim = len(x0)
    nw = max(n_walkers, 2 * ndim + 8)
    if nw % 2 == 1:
        nw += 1

    # Analyticity prior widths (Hill-Paz boundedness):
    # a_k / Ag0 ~ N(0, prior_sigma_z^2); c_k ~ N(0, (prior_sigma_z * 0.8)^2); higher k damped mildly or uniform Hill-Paz
    sig_a = prior_sigma_z * Ag0_m
    sig_c = prior_sigma_z * 0.8

    def log_prob_batch(X: np.ndarray) -> np.ndarray:
        Ag0 = X[:, 0]
        a_h = X[:, 1 : 1 + k_max]
        Cg0 = X[:, 1 + k_max]
        c_h = X[:, 2 + k_max : 2 + 2 * k_max]
        off = 2 + 2 * k_max
        if is_hqcd:
            ne = X[:, off]
            ng = X[:, off + 1]
            nc = X[:, off + 2]
        else:
            ng = X[:, off]
            nc = X[:, off + 1]

        lp = -0.5 * ((Ag0 - Ag0_m) / Ag0_s) ** 2
        lp += -0.5 * np.sum((a_h / sig_a) ** 2, axis=1)
        lp += -0.5 * np.sum((c_h / sig_c) ** 2, axis=1)
        lp += -0.5 * (((ng - 1.0) / 0.195) ** 2 + ((nc - 1.0) / 0.1113) ** 2)

        # Enforce basic physical positivity of Ag(t) on 0 <= -t <= 2 GeV^2 (and optional monotonicity)
        Ag_g = Ag0[:, None] + a_h @ B_grid
        valid = np.all(Ag_g > 0.0, axis=1)
        if enforce_monotone_Ag:
            valid = valid & np.all(np.diff(Ag_g, axis=1) <= 0.0, axis=1)
        lp = np.where(valid, lp, -np.inf)

        Ag_t = Ag0[:, None] + a_h @ B_data
        Cg_t = Cg0[:, None] + c_h @ B_data

        if is_hqcd:
            comb = (Ag_t + 4.0 * (eta_arr[None, :] ** 2) * Cg_t) / Ag0[:, None]
            pred = (ne[:, None] ** 2) * ftilde_mz22[None, :] * (comb**2)
        else:
            Aq_t = (1.0 - Ag0)[:, None] * Aq_shape_data[None, :]
            Cq_t = np.broadcast_to(Cq_data[None, :], Ag_t.shape)
            Hq = (2.0 / (xi_arr[None, :] ** 2)) * (Aq_t + 4.0 * (xi_arr[None, :] ** 2) * Cq_t)
            Hg = (2.0 / (xi_arr[None, :] ** 2)) * (Ag_t + 4.0 * (xi_arr[None, :] ** 2) * Cg_t)
            Eq = (2.0 / (xi_arr[None, :] ** 2)) * (-4.0 * (xi_arr[None, :] ** 2) * Cq_t)
            Eg_f = (2.0 / (xi_arr[None, :] ** 2)) * (-4.0 * (xi_arr[None, :] ** 2) * Cg_t)
            H_eff = c_eff[0] * Hq + c_eff[1] * Hg
            E_eff = c_eff[0] * Eq + c_eff[1] * Eg_f
            lp = np.where(np.all((H_eff + E_eff) > 0.0, axis=1), lp, -np.inf)
            G2 = (1.0 - xi_arr[None, :] ** 2) * (H_eff + E_eff) ** 2 - 2.0 * E_eff * (H_eff + E_eff) + (1.0 - t_arr[None, :] / (4.0 * MN**2)) * E_eff**2
            pred = pref_gpd[None, :] * G2

        scale_vec = np.where(dsid[None, :] == 0, ng[:, None], nc[:, None])
        pred = pred * scale_vec
        chi2_exp = np.sum(((pred - y[None, :]) ** 2) / sig2_data[None, :], axis=1)
        return lp - 0.5 * chi2_exp

    mc = run_ensemble_mcmc(
        log_prob_batch, np.array(x0, dtype=float), bounds,
        n_walkers=nw, n_chains=n_chains, n_burn=n_burn, n_steps=n_steps, seed=seed, init_scale=0.03,
    )
    S = mc["samples"]
    stride = max(1, len(S) // 8000)
    St = S[::stride]
    Ag0_s_arr = St[:, 0]
    a_h_s = St[:, 1 : 1 + k_max]
    Cg0_s_arr = St[:, 1 + k_max]
    c_h_s = St[:, 2 + k_max : 2 + 2 * k_max]

    Ag_grid = Ag0_s_arr[:, None] + a_h_s @ B_grid
    Dg_grid = 4.0 * (Cg0_s_arr[:, None] + c_h_s @ B_grid)
    # Exact analytic derivative dAg/dt|_{t=0}
    dz0 = zexp_deriv_at_0(np.ones(k_max), anchored=True, mpi=mpi_cut, t_max_opt=2.0)  # placeholder
    # Vectorized exact derivative: sum_{k=1}^{k_max} k * a_k * z0^(k-1) * dz_dt(0)
    from models import dz_dt_at_0
    dz0_val = dz_dt_at_0(mpi=mpi_cut, t_max_opt=2.0)
    k_vec = np.arange(1, k_max + 1, dtype=float)
    z0_pows = k_vec * (z0 ** (k_vec - 1.0)) * dz0_val
    dAg_dt0 = a_h_s @ z0_pows

    summary = summarize_gff_posterior(Ag_grid, Dg_grid, dAg_dt0, Ag0_s_arr, 4.0 * Cg0_s_arr)
    return {
        "model": model_type,
        "k_max": k_max,
        "mpi_cut": mpi_cut,
        "prior_sigma_z": prior_sigma_z,
        "enforce_monotone_Ag": enforce_monotone_Ag,
        "n_pts": n_pts,
        "n_params": ndim,
        "diagnostics": mc["diagnostics"],
        "gff": summary,
    }


def strip_private(obj):
    """Recursively strip private '_' numpy arrays before JSON serialization."""
    if isinstance(obj, dict):
        return {k: strip_private(v) for k, v in obj.items() if not k.startswith("_")}
    if isinstance(obj, list):
        return [strip_private(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    return obj


def main():
    t0_wall = time.time()
    raw = load_data()
    exp = build_exp_arrays(raw, ("gluex_2023", "clas12_2026"))
    print(f"Loaded {len(exp['mt'])} verbatim differential cross section points (GlueX 2023: 27, CLAS12 2026: 21)")
    for xc in (0.40, 0.45, 0.50, 0.55):
        n_g = int(np.sum((exp["dsid"] == 0) & (exp["xi"] > xc)))
        n_c = int(np.sum((exp["dsid"] == 1) & (exp["xi"] > xc)))
        print(f"  xi > {xc:.2f}: total={n_g + n_c} (GlueX={n_g}, CLAS12={n_c})")

    results = {"data_counts": {}}
    for xc in (0.40, 0.45, 0.50, 0.55):
        n_g = int(np.sum((exp["dsid"] == 0) & (exp["xi"] > xc)))
        n_c = int(np.sum((exp["dsid"] == 1) & (exp["xi"] > xc)))
        results["data_counts"][f"xi_gt_{xc:.2f}"] = {"total": n_g + n_c, "gluex": n_g, "clas12": n_c}

    # 1. Exact Benchmarks
    print("\n[Stage 1] Running exact benchmarks & limiting-case tests...")
    results["benchmarks"] = run_benchmarks(raw)
    print("  CLAS12 LO GPD benchmark:", results["benchmarks"]["clas12_tableIII_LO_GPD"]["reproduced"])
    print("  NLO->LO conformal max rel err:", results["benchmarks"]["nlo_reduces_to_lo_conformal_max_rel_err"])

    # Lattice ensembles at common MSbar(mu=2 GeV)
    lat = hackett_lattice_curves(raw, T_GRID, n_mc=8000, seed=101)
    # Build ETMC-continuum-normalized lattice benchmark: Hackett t-shape * ETMC continuum A_g(0)=0.372(35)
    rng_lat = np.random.default_rng(202)
    etmc_Ag0 = rng_lat.normal(0.372, 0.0349, size=8000)
    etmc_Ag_shape = lat["Ag"]["zexp_samples"] / lat["Ag"]["zexp_samples"][:, 0:1]
    etmc_Ag_grid = etmc_Ag0[:, None] * etmc_Ag_shape
    # Exact per-sample derivatives dA_g/dt|_{t=0} for Hackett dipole, z-exp, and ETMC-rescaled lattice baselines
    dAg_hack_dp = lat["Ag"]["dipole_dF_dt0"]
    lat_summary_dp = summarize_gff_posterior(
        lat["Ag"]["dipole_samples"], lat["Dg"]["dipole_samples"],
        dAg_hack_dp, lat["Ag"]["dipole_samples"][:, 0], lat["Dg"]["dipole_samples"][:, 0],
        lat["Aq"]["dipole_dF_dt0"], lat["Dq"]["dipole_samples"][:, 0],
    )
    dAg_hack_z_arr = lat["Ag"]["zexp_dF_dt0"]
    lat_summary_z = summarize_gff_posterior(
        lat["Ag"]["zexp_samples"], lat["Dg"]["zexp_samples"],
        dAg_hack_z_arr, lat["Ag"]["zexp_samples"][:, 0], lat["Dg"]["zexp_samples"][:, 0],
        lat["Aq"]["zexp_dF_dt0"], lat["Dq"]["zexp_samples"][:, 0],
    )
    lat_summary_etmc_rescaled = summarize_gff_posterior(
        etmc_Ag_grid, lat["Dg"]["zexp_samples"],
        dAg_hack_z_arr * (etmc_Ag0 / lat["Ag"]["zexp_samples"][:, 0]),
        etmc_Ag0, lat["Dg"]["zexp_samples"][:, 0],
        lat["Aq"]["zexp_dF_dt0"] * ((1.0 - etmc_Ag0) / lat["Aq"]["zexp_samples"][:, 0]),
        lat["Dq"]["zexp_samples"][:, 0],
    )

    results["lattice_baselines"] = {
        "hackett_dipole_2GeV": strip_private(lat_summary_dp),
        "hackett_zexp_2GeV": strip_private(lat_summary_z),
        "etmc_cont_Ag0_plus_hackett_shape_2GeV": strip_private(lat_summary_etmc_rescaled),
        "assumed_correlations": {
            "note": (
                "Hackett et al. (2310.08484 Table I and Supp. Table tab:fitparams) publish marginal "
                "means and errors only, without parameter correlation matrices or cross-GFF covariances. "
                "Default hackett_lattice_curves assumes z-expansion rho01=rho02=0 with rho12 solved from "
                "Table I sigma(F(0)) and clipped to [-0.95, 0.95], dipole rho(alpha, Lambda)=0, and zero "
                "cross-GFF covariance Cov(Ag, Dg)=0."
            ),
            "zexp_per_gff": {k: lat[k]["zexp_assumed_corr"] for k in ("Ag", "Aq", "Dg", "Dq")},
            "dipole_rho_alpha_Lambda": 0.0,
            "cross_gff_correlation": 0.0,
        },
    }

    # Build Hackett finite-t likelihood object (4 points: 0.25, 0.50, 1.00, 1.50 GeV^2) for joint fits
    t_lat_idx = [1, 2, 4, 5]
    t_lat_pts = T_GRID[t_lat_idx]
    def _make_lat_lik(shape_only=False, aq_shape_only=True, use_anchor_prior=False):
        obj = {
            "t_lat": t_lat_pts,
            "rescale_shape_only": shape_only,
            "rescale_Aq_shape_only": aq_shape_only,
            "use_anchor_prior": use_anchor_prior,
        }
        for key in ("Ag", "Aq", "Dg", "Dq"):
            samp = lat[key]["zexp_samples"][:, t_lat_idx]
            if (shape_only and key == "Ag") or (aq_shape_only and key == "Aq"):
                samp = samp / lat[key]["zexp_samples"][:, 0:1]
            mu = np.mean(samp, axis=0)
            cov = np.cov(samp, rowvar=False)
            eigv, eigu = np.linalg.eigh(cov)
            keep = eigv > 1e-6 * np.max(eigv)
            icov = (eigu[:, keep] / eigv[keep]) @ eigu[:, keep].T
            obj[f"{key}_mu"] = mu
            obj[f"{key}_icov"] = icov
        return obj

    # Zero double-counting:
    # - lat_lik_full: Hackett Ag(t_lat) supplies Ag0 & slope ONCE; Aq(t_lat)/Aq0 supplies quark shape ONCE; no duplicate Ag0 or quark priors!
    # - lat_lik_shape: ETMC anchor supplies Ag0 ONCE; Hackett supplies normalized Ag & Aq shapes + Dg, Dq ONCE; no duplicate quark priors!
    lat_lik_full = _make_lat_lik(shape_only=False, aq_shape_only=True, use_anchor_prior=False)
    lat_lik_shape = _make_lat_lik(shape_only=True, aq_shape_only=True, use_anchor_prior=True)

    # 2. Main Multi-Model Suite in Common MSbar(mu = 2.0 GeV)
    print("\n[Stage 2] Running primary multi-model MCMC suite (common MSbar mu = 2.0 GeV)...")
    ANCHORS = {
        "CT18": (0.414, 0.008),
        "ETMC26": (0.372, 0.0349),
        "Hackett24": (0.501, 0.027),
    }
    models_out = {}

    specs = [
        # (key, model_type, anchor_key, pA, pC, xi_min, mu_f, th_err_dsig, use_corr_norm, cusp, Bg, lat_lik, seed)
        # --- Primary comparison at CT18 anchor ---
        ("LO_GPD_CT18_trip",      "LO_GPD",         "CT18",      3, 3, 0.45, 1.5, 0.00, True,  False, False, None, 11),
        ("LO_GPD_CT18_diptrip",   "LO_GPD",         "CT18",      2, 3, 0.45, 1.5, 0.00, True,  False, False, None, 12),
        ("LO_GPD_conf_CT18",      "LO_GPD_conf",    "CT18",      2, 3, 0.45, 1.5, 0.00, True,  False, False, None, 13),
        ("NLO_GPD_CT18_th00",     "NLO_GPD",        "CT18",      2, 3, 0.45, 1.5, 0.00, True,  False, False, None, 14),
        ("NLO_GPD_CT18_th30",     "NLO_GPD",        "CT18",      2, 3, 0.45, 1.5, 0.30, True,  False, False, None, 15),
        ("NLO_GPD_CT18_th60",     "NLO_GPD",        "CT18",      2, 3, 0.45, 1.5, 0.60, True,  False, False, None, 16),
        ("NLO_GPD_CT18_trip",     "NLO_GPD",        "CT18",      3, 3, 0.45, 1.5, 0.30, True,  False, False, None, 17),
        ("hQCD_fixed_CT18_trip",  "hQCD_fixed",     "CT18",      3, 3, 0.00, 1.5, 0.00, True,  False, False, None, 18),
        ("hQCD_marg_CT18_trip",   "hQCD_marg",      "CT18",      3, 3, 0.00, 1.5, 0.00, True,  False, False, None, 19),
        ("hQCD_marg_CT18_diptrip","hQCD_marg",      "CT18",      2, 3, 0.00, 1.5, 0.00, True,  False, False, None, 20),
        ("hQCD_mz19_CT18_diptrip","hQCD_mz19_marg", "CT18",      2, 3, 0.00, 1.5, 0.00, True,  False, False, None, 21),
        # --- ETMC 2026 continuum physical-m_pi anchor (A_g(0)=0.372 +/- 0.035) ---
        ("LO_GPD_ETMC26",         "LO_GPD",         "ETMC26",    2, 3, 0.45, 1.5, 0.00, True,  False, False, None, 22),
        ("NLO_GPD_ETMC26_th00",   "NLO_GPD",        "ETMC26",    2, 3, 0.45, 1.5, 0.00, True,  False, False, None, 23),
        ("NLO_GPD_ETMC26_th30",   "NLO_GPD",        "ETMC26",    2, 3, 0.45, 1.5, 0.30, True,  False, False, None, 24),
        ("NLO_GPD_ETMC26_th60",   "NLO_GPD",        "ETMC26",    2, 3, 0.45, 1.5, 0.60, True,  False, False, None, 25),
        ("hQCD_marg_ETMC26",      "hQCD_marg",      "ETMC26",    2, 3, 0.00, 1.5, 0.00, True,  False, False, None, 26),
        # --- Hackett single-ensemble anchor (A_g(0)=0.501 +/- 0.027) ---
        ("NLO_GPD_Hackett24_th30","NLO_GPD",        "Hackett24", 2, 3, 0.45, 1.5, 0.30, True,  False, False, None, 27),
        ("hQCD_marg_Hackett24",   "hQCD_marg",      "Hackett24", 2, 3, 0.00, 1.5, 0.00, True,  False, False, None, 28),
        # --- Joint Experimental + Lattice Fits ---
        ("Joint_NLO_HackettFull", "NLO_GPD",        "Hackett24", 2, 3, 0.45, 1.5, 0.30, True,  False, False, lat_lik_full, 29),
        ("Joint_NLO_ETMC_HShape", "NLO_GPD",        "ETMC26",    2, 3, 0.45, 1.5, 0.30, True,  False, False, lat_lik_shape, 30),
        ("Joint_hQCD_ETMC_HShape","hQCD_marg",      "ETMC26",    2, 3, 0.00, 1.5, 0.00, True,  False, False, lat_lik_shape, 31),
        # --- Factorial hQCD normalization vs A_g multipole-power check (fixed N*e=2.549 with dipole A_g) ---
        ("hQCD_fixed_CT18_diptrip","hQCD_fixed",    "CT18",      2, 3, 0.00, 1.5, 0.00, True,  False, False, None, 118),
    ]

    for sp in specs:
        key, mtype, akey, pA, pC, xmin, muf, th, cn, cusp, bg, llik, sd = sp
        # Burn-in/steps tuned for clean convergence (Rhat <= 1.03) across all 22 models
        is_slow_gpd = (mtype in ("LO_GPD", "LO_GPD_conf", "NLO_GPD")) and (llik is None)
        is_two_valley_sharp = key in ("NLO_GPD_CT18_th00", "LO_GPD_conf_CT18")
        nw_run = 48 if is_two_valley_sharp else 32
        nb_run = 4000 if is_two_valley_sharp else (3200 if is_slow_gpd else 1400)
        ns_run = 10000 if is_two_valley_sharp else (6400 if is_slow_gpd else 2000)
        res = run_multipole_fit(
            exp, mtype, ANCHORS[akey], pA=pA, pC=pC, xi_min=xmin, mu_f=muf,
            th_err_dsig=th, use_corr_norm=cn, include_cusp=cusp, include_Bg=bg,
            joint_hackett_shape=llik, n_walkers=nw_run, n_chains=4, n_burn=nb_run, n_steps=ns_run, seed=sd,
        )
        models_out[key] = res
        g = res["gff"]
        print(
            f"  {key:24s}: N={res['n_pts']:2d}, chi2/N={res['chi2_exp_per_pt']:.2f}, "
            f"Rhat={res['diagnostics']['rhat_max']:.4f}, ESS={res['diagnostics']['ess_min']:.0f} | "
            f"Ag(0.5)={g['Ag_mean'][2]:.3f}({g['Ag_std'][2]:.3f}), "
            f"Dg(0)={g['Dg_mean'][0]:+.2f}({g['Dg_std'][0]:.2f}), "
            f"Dg(0.5)={g['Dg_mean'][2]:+.3f}({g['Dg_std'][2]:.3f})",
            flush=True,
        )

    # 3. Systematic Sensitivity Suite (xi_min, mu_F scale, nf=4, cusp, Bg, diagonal vs correlated norm)
    print("\n[Stage 3] Running systematic sensitivity scans (xi_min, mu_F, nf, cusp, B_g, norm)...")
    sens = {}
    sens_specs = [
        ("xi_0.40", "NLO_GPD", "CT18", 2, 3, 0.40, 1.50, 3, 0.30, True,  False, False, 41),
        ("xi_0.45", "NLO_GPD", "CT18", 2, 3, 0.45, 1.50, 3, 0.30, True,  False, False, 42),
        ("xi_0.50", "NLO_GPD", "CT18", 2, 3, 0.50, 1.50, 3, 0.30, True,  False, False, 43),
        ("xi_0.55", "NLO_GPD", "CT18", 2, 3, 0.55, 1.50, 3, 0.30, True,  False, False, 44),
        ("muF_1.06","NLO_GPD", "CT18", 2, 3, 0.45, 1.06, 3, 0.30, True,  False, False, 45),
        ("muF_1.27","NLO_GPD", "CT18", 2, 3, 0.45, 1.27, 3, 0.30, True,  False, False, 46),
        ("muF_2.00","NLO_GPD", "CT18", 2, 3, 0.45, 2.00, 3, 0.30, True,  False, False, 47),
        ("muF_3.00","NLO_GPD", "CT18", 2, 3, 0.45, 3.00, 3, 0.30, True,  False, False, 48),
        ("nf_4",    "NLO_GPD", "CT18", 2, 3, 0.45, 1.50, 4, 0.30, True,  False, False, 49),
        ("with_cusp","NLO_GPD","CT18", 2, 3, 0.45, 1.50, 3, 0.30, True,  True,  False, 50),
        ("with_Bg", "NLO_GPD", "CT18", 2, 3, 0.45, 1.50, 3, 0.30, True,  False, True,  51),
        ("diag_err","NLO_GPD", "CT18", 2, 3, 0.45, 1.50, 3, 0.30, False, False, False, 52),
        ("hQCD_cusp","hQCD_marg","CT18",2,3, 0.00, 1.50, 3, 0.00, True,  True,  False, 53),
    ]
    for sk, mtype, akey, pA, pC, xmin, muf, nf_v, th, cn, cusp, bg, sd in sens_specs:
        nb_s = 2600 if mtype == "NLO_GPD" else 1300
        ns_s = 4800 if mtype == "NLO_GPD" else 1800
        r = run_multipole_fit(
            exp, mtype, ANCHORS[akey], pA=pA, pC=pC, xi_min=xmin, mu_f=muf, nf=nf_v,
            th_err_dsig=th, use_corr_norm=cn, include_cusp=cusp, include_Bg=bg,
            n_walkers=32, n_chains=4, n_burn=nb_s, n_steps=ns_s, seed=sd,
        )
        sens[sk] = r
        g = r["gff"]
        print(
            f"  sens[{sk:10s}]: N={r['n_pts']:2d}, Rhat={r['diagnostics']['rhat_max']:.4f} | "
            f"Ag(0.5)={g['Ag_mean'][2]:.3f}({g['Ag_std'][2]:.3f}), "
            f"Dg(0)={g['Dg_mean'][0]:+.2f}({g['Dg_std'][0]:.2f}), Dg(0.5)={g['Dg_mean'][2]:+.3f}({g['Dg_std'][2]:.3f})",
            flush=True,
        )

    # 4. Convergence Table 1: z-expansion k_max = 2, 3, 4, 5, 6 (one order beyond k_max=5!)
    print("\n[Stage 4] Running z-expansion convergence table (k_max = 2, 3, 4, 5, 6)...", flush=True)
    zexp_conv = {"NLO_GPD_CT18": [], "hQCD_marg_CT18": [], "NLO_GPD_ETMC26": [], "prior_and_mpi_checks": []}
    for kmax in (2, 3, 4, 5, 6):
        rz_nlo = run_zexp_fit(exp, "NLO_GPD", ANCHORS["CT18"], k_max=kmax, mpi_cut=MPI_HACKETT, prior_sigma_z=3.0, xi_min=0.45, th_err_dsig=0.30, n_burn=1300, n_steps=1900, seed=100 + kmax)
        rz_hq = run_zexp_fit(exp, "hQCD_marg", ANCHORS["CT18"], k_max=kmax, mpi_cut=MPI_HACKETT, prior_sigma_z=3.0, th_err_dsig=0.0, n_burn=1300, n_steps=1900, seed=200 + kmax)
        zexp_conv["NLO_GPD_CT18"].append(rz_nlo)
        zexp_conv["hQCD_marg_CT18"].append(rz_hq)
        print(
            f"  k_max={kmax}: NLO Ag(0.5)={rz_nlo['gff']['Ag_mean'][2]:.3f}({rz_nlo['gff']['Ag_std'][2]:.3f}), "
            f"Dg(0)={rz_nlo['gff']['Dg_mean'][0]:+.2f}({rz_nlo['gff']['Dg_std'][0]:.2f}), "
            f"Dg(0.5)={rz_nlo['gff']['Dg_mean'][2]:+.3f}({rz_nlo['gff']['Dg_std'][2]:.3f}), Rhat={rz_nlo['diagnostics']['rhat_max']:.4f} | "
            f"hQCD Ag(0.5)={rz_hq['gff']['Ag_mean'][2]:.3f}({rz_hq['gff']['Ag_std'][2]:.3f}), "
            f"Dg(0)={rz_hq['gff']['Dg_mean'][0]:+.2f}({rz_hq['gff']['Dg_std'][0]:.2f}), Rhat={rz_hq['diagnostics']['rhat_max']:.4f}",
            flush=True,
        )
    # Also run k_max = 4 on ETMC26 anchor + physical m_pi = 0.135 GeV and prior_sigma_z = 5.0 checks!
    rz_etmc4 = run_zexp_fit(exp, "NLO_GPD", ANCHORS["ETMC26"], k_max=4, mpi_cut=MPI_HACKETT, prior_sigma_z=3.0, xi_min=0.45, th_err_dsig=0.30, n_burn=1300, n_steps=1900, seed=304)
    zexp_conv["NLO_GPD_ETMC26"].append(rz_etmc4)
    rz_phys_pi = run_zexp_fit(exp, "NLO_GPD", ANCHORS["CT18"], k_max=4, mpi_cut=MPI_PHYS, prior_sigma_z=3.0, xi_min=0.45, th_err_dsig=0.30, n_burn=1300, n_steps=1900, seed=305)
    rz_wide_pr = run_zexp_fit(exp, "NLO_GPD", ANCHORS["CT18"], k_max=4, mpi_cut=MPI_HACKETT, prior_sigma_z=5.0, xi_min=0.45, th_err_dsig=0.30, n_burn=1300, n_steps=1900, seed=306)
    zexp_conv["prior_and_mpi_checks"] = [
        {"label": "kmax4_mpi_phys_135MeV", "res": rz_phys_pi},
        {"label": "kmax4_prior_sigma5", "res": rz_wide_pr},
    ]
    # Supplementary diagnostic: enforce monotonic A_g(t) on k_max=4 to isolate non-monotonic bulge vs error inflation
    rz_nlo_mono4 = run_zexp_fit(exp, "NLO_GPD", ANCHORS["CT18"], k_max=4, mpi_cut=MPI_HACKETT, prior_sigma_z=3.0, xi_min=0.45, th_err_dsig=0.30, enforce_monotone_Ag=True, n_burn=1300, n_steps=1900, seed=704)
    rz_hq_mono4 = run_zexp_fit(exp, "hQCD_marg", ANCHORS["CT18"], k_max=4, mpi_cut=MPI_HACKETT, prior_sigma_z=3.0, xi_min=0.0, th_err_dsig=0.0, enforce_monotone_Ag=True, n_burn=1300, n_steps=1900, seed=804)
    zexp_conv["monotone_Ag_kmax4_checks"] = {
        "NLO_GPD_CT18": rz_nlo_mono4,
        "hQCD_marg_CT18": rz_hq_mono4,
    }

    # 5. Convergence Table 2: MCMC length & independent seed convergence (N_steps = 800, 1600, 3200, 6400)
    print("\n[Stage 5] Running MCMC convergence table (N_steps = 800, 1600, 3200, 6400 + independent seed)...", flush=True)
    mcmc_conv = []
    for nst, sd in ((800, 501), (1600, 502), (3200, 503), (6400, 504), (3200, 999)):
        rm = run_multipole_fit(
            exp, "NLO_GPD", ANCHORS["CT18"], pA=2, pC=3, xi_min=0.45, mu_f=1.5,
            th_err_dsig=0.30, use_corr_norm=True, n_walkers=32, n_chains=4, n_burn=max(1000, nst // 2), n_steps=nst, seed=sd,
        )
        mcmc_conv.append({
            "n_steps": nst, "seed": sd,
            "rhat_max": rm["diagnostics"]["rhat_max"],
            "ess_min": rm["diagnostics"]["ess_min"],
            "tau_int_max": rm["diagnostics"]["tau_int_max"],
            "mA_mean": rm["params"]["mA"]["mean"], "mA_std": rm["params"]["mA"]["std"],
            "Cg0_mean": rm["params"]["Cg0"]["mean"], "Cg0_std": rm["params"]["Cg0"]["std"],
            "Ag_0.5_mean": rm["gff"]["Ag_mean"][2], "Dg_0.5_mean": rm["gff"]["Dg_mean"][2],
        })
        print(f"  N_steps={nst:5d} (seed={sd}): Rhat={rm['diagnostics']['rhat_max']:.4f}, ESS={rm['diagnostics']['ess_min']:.0f}, mA={rm['params']['mA']['mean']:.4f}, Cg0={rm['params']['Cg0']['mean']:+.4f}", flush=True)

    # 6. Pairwise Independent-Posterior Mahalanobis Comparison Matrices in Common MSbar(mu = 2.0 GeV)
    print("\n[Stage 6] Computing pairwise independent-posterior Mahalanobis comparison indices...")
    cmp_pool = {
        "Hackett24_zexp": lat_summary_z,
        "Hackett24_dipole": lat_summary_dp,
        "ETMC26_Ag0_HShape": lat_summary_etmc_rescaled,
        "LO_GPD_CT18_trip": models_out["LO_GPD_CT18_trip"]["gff"],
        "NLO_GPD_CT18_th00": models_out["NLO_GPD_CT18_th00"]["gff"],
        "NLO_GPD_CT18_th30": models_out["NLO_GPD_CT18_th30"]["gff"],
        "NLO_GPD_CT18_th60": models_out["NLO_GPD_CT18_th60"]["gff"],
        "NLO_GPD_ETMC26_th30": models_out["NLO_GPD_ETMC26_th30"]["gff"],
        "NLO_GPD_zexp_k4_CT18": zexp_conv["NLO_GPD_CT18"][2]["gff"],
        "NLO_GPD_zexp_k4_mono_CT18": rz_nlo_mono4["gff"],
        "hQCD_fixed_CT18_trip": models_out["hQCD_fixed_CT18_trip"]["gff"],
        "hQCD_fixed_CT18_diptrip": models_out["hQCD_fixed_CT18_diptrip"]["gff"],
        "hQCD_marg_CT18_trip": models_out["hQCD_marg_CT18_trip"]["gff"],
        "hQCD_marg_CT18_diptrip": models_out["hQCD_marg_CT18_diptrip"]["gff"],
        "hQCD_mz19_CT18_diptrip": models_out["hQCD_mz19_CT18_diptrip"]["gff"],
        "hQCD_marg_ETMC26": models_out["hQCD_marg_ETMC26"]["gff"],
        "hQCD_zexp_k4_CT18": zexp_conv["hQCD_marg_CT18"][2]["gff"],
        "hQCD_zexp_k4_mono_CT18": rz_hq_mono4["gff"],
    }
    pairs_to_test = [
        ("LO_GPD_CT18_trip", "Hackett24_zexp"),
        ("LO_GPD_CT18_trip", "ETMC26_Ag0_HShape"),
        ("LO_GPD_CT18_trip", "hQCD_fixed_CT18_trip"),
        ("NLO_GPD_CT18_th00", "Hackett24_zexp"),
        ("NLO_GPD_CT18_th30", "Hackett24_zexp"),
        ("NLO_GPD_CT18_th60", "Hackett24_zexp"),
        ("NLO_GPD_CT18_th30", "ETMC26_Ag0_HShape"),
        ("NLO_GPD_ETMC26_th30", "ETMC26_Ag0_HShape"),
        ("NLO_GPD_ETMC26_th30", "Hackett24_zexp"),
        ("NLO_GPD_CT18_th30", "hQCD_fixed_CT18_trip"),
        ("NLO_GPD_CT18_th30", "hQCD_marg_CT18_diptrip"),
        ("NLO_GPD_ETMC26_th30", "hQCD_marg_ETMC26"),
        ("NLO_GPD_zexp_k4_CT18", "hQCD_zexp_k4_CT18"),
        ("NLO_GPD_zexp_k4_mono_CT18", "hQCD_zexp_k4_mono_CT18"),
        ("NLO_GPD_zexp_k4_CT18", "Hackett24_zexp"),
        ("NLO_GPD_zexp_k4_CT18", "ETMC26_Ag0_HShape"),
        ("hQCD_zexp_k4_CT18", "Hackett24_zexp"),
        ("hQCD_fixed_CT18_trip", "Hackett24_zexp"),
        ("hQCD_fixed_CT18_diptrip", "Hackett24_zexp"),
        ("hQCD_marg_CT18_trip", "Hackett24_zexp"),
        ("hQCD_marg_CT18_diptrip", "Hackett24_zexp"),
        ("hQCD_mz19_CT18_diptrip", "Hackett24_zexp"),
        ("hQCD_marg_ETMC26", "ETMC26_Ag0_HShape"),
        ("Hackett24_zexp", "ETMC26_Ag0_HShape"),
    ]
    pair_shared_meta = {
        ("LO_GPD_CT18_trip", "Hackett24_zexp"): (True, "None (disjoint data; assumed Hackett lattice cov.)", "independent_data_assumed_lattice_cov"),
        ("LO_GPD_CT18_trip", "ETMC26_Ag0_HShape"): (True, "None (disjoint data; assumed Hackett lattice cov.)", "independent_data_assumed_lattice_cov"),
        ("LO_GPD_CT18_trip", "hQCD_fixed_CT18_trip"): (False, "25 GlueX+CLAS12 pts (xi>0.45) + CT18 A_g(0)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_CT18_th00", "Hackett24_zexp"): (False, "Hackett quark-GFF priors (same lattice ensemble)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_CT18_th30", "Hackett24_zexp"): (False, "Hackett quark-GFF priors (same lattice ensemble)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_CT18_th60", "Hackett24_zexp"): (False, "Hackett quark-GFF priors (same lattice ensemble)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_CT18_th30", "ETMC26_Ag0_HShape"): (False, "Hackett quark-GFF priors (same lattice ensemble)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_ETMC26_th30", "ETMC26_Ag0_HShape"): (False, "ETMC26 A_g(0) + Hackett quark-GFF priors", "descriptive_independent_posterior_index"),
        ("NLO_GPD_ETMC26_th30", "Hackett24_zexp"): (False, "Hackett quark-GFF priors (same lattice ensemble)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_CT18_th30", "hQCD_fixed_CT18_trip"): (False, "25 GlueX+CLAS12 pts (xi>0.45) + CT18 A_g(0)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_CT18_th30", "hQCD_marg_CT18_diptrip"): (False, "25 GlueX+CLAS12 pts (xi>0.45) + CT18 A_g(0)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_ETMC26_th30", "hQCD_marg_ETMC26"): (False, "25 GlueX+CLAS12 pts (xi>0.45) + ETMC26 A_g(0)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_zexp_k4_CT18", "hQCD_zexp_k4_CT18"): (False, "25 GlueX+CLAS12 pts (xi>0.45) + CT18 A_g(0)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_zexp_k4_mono_CT18", "hQCD_zexp_k4_mono_CT18"): (False, "25 GlueX+CLAS12 pts (xi>0.45) + CT18 A_g(0)", "descriptive_independent_posterior_index"),
        ("NLO_GPD_zexp_k4_CT18", "Hackett24_zexp"): (False, "Fixed Hackett quark-GFF shape/values", "descriptive_independent_posterior_index"),
        ("NLO_GPD_zexp_k4_CT18", "ETMC26_Ag0_HShape"): (False, "Fixed Hackett quark-GFF shape/values", "descriptive_independent_posterior_index"),
        ("hQCD_zexp_k4_CT18", "Hackett24_zexp"): (True, "None (disjoint data; assumed Hackett lattice cov.)", "independent_data_assumed_lattice_cov"),
        ("hQCD_fixed_CT18_trip", "Hackett24_zexp"): (True, "None (disjoint data; assumed Hackett lattice cov.)", "independent_data_assumed_lattice_cov"),
        ("hQCD_fixed_CT18_diptrip", "Hackett24_zexp"): (True, "None (disjoint data; assumed Hackett lattice cov.)", "independent_data_assumed_lattice_cov"),
        ("hQCD_marg_CT18_trip", "Hackett24_zexp"): (True, "None (disjoint data; assumed Hackett lattice cov.)", "independent_data_assumed_lattice_cov"),
        ("hQCD_marg_CT18_diptrip", "Hackett24_zexp"): (True, "None (disjoint data; assumed Hackett lattice cov.)", "independent_data_assumed_lattice_cov"),
        ("hQCD_mz19_CT18_diptrip", "Hackett24_zexp"): (True, "None (disjoint data; assumed Hackett lattice cov.)", "independent_data_assumed_lattice_cov"),
        ("hQCD_marg_ETMC26", "ETMC26_Ag0_HShape"): (False, "ETMC26 A_g(0) prior/anchor (plus assumed Hackett cov.)", "descriptive_independent_posterior_index"),
        ("Hackett24_zexp", "ETMC26_Ag0_HShape"): (False, "Hackett t-shape A_g(t)/A_g(0) + identical Hackett D_g(t)", "descriptive_independent_posterior_index"),
    }
    tensions = {}
    for a, b in pairs_to_test:
        ga, gb = cmp_pool[a], cmp_pool[b]
        t_all = mahalanobis_tension(ga["_mahal_mu"], ga["_mahal_cov"], gb["_mahal_mu"], gb["_mahal_cov"], rel_eig_tol=1e-2)
        t_nf = mahalanobis_tension(ga["_mahal_nf_mu"], ga["_mahal_nf_cov"], gb["_mahal_nf_mu"], gb["_mahal_nf_cov"], rel_eig_tol=1e-2)
        t_Ag = mahalanobis_tension(ga["_Ag_mahal_mu"], ga["_Ag_mahal_cov"], gb["_Ag_mahal_mu"], gb["_Ag_mahal_cov"], rel_eig_tol=1e-2)
        t_Dg = mahalanobis_tension(ga["_Dg_mahal_mu"], ga["_Dg_mahal_cov"], gb["_Dg_mahal_mu"], gb["_Dg_mahal_cov"], rel_eig_tol=1e-2)
        t_Dg_nf = mahalanobis_tension(ga["_Dg_nf_mu"], ga["_Dg_nf_cov"], gb["_Dg_nf_mu"], gb["_Dg_nf_cov"], rel_eig_tol=1e-2)
        # Descriptive quadrature 1D comparison ratios at -t = [0.0, 0.5, 1.0, 1.5, 2.0] GeV^2 and full T_GRID
        pt_idx = (0, 2, 4, 5, 6)
        z_pt_A = [float((ga["Ag_mean"][i] - gb["Ag_mean"][i]) / np.hypot(ga["Ag_std"][i], gb["Ag_std"][i])) for i in pt_idx]
        z_pt_D = [float((ga["Dg_mean"][i] - gb["Dg_mean"][i]) / np.hypot(ga["Dg_std"][i], gb["Dg_std"][i])) for i in pt_idx]
        diff_A_all = [float(ga["Ag_mean"][i] - gb["Ag_mean"][i]) for i in range(len(T_GRID))]
        err_A_all = [float(np.hypot(ga["Ag_std"][i], gb["Ag_std"][i])) for i in range(len(T_GRID))]
        diff_D_all = [float(ga["Dg_mean"][i] - gb["Dg_mean"][i]) for i in range(len(T_GRID))]
        err_D_all = [float(np.hypot(ga["Dg_std"][i], gb["Dg_std"][i])) for i in range(len(T_GRID))]
        is_indep_data, shared_desc, calib_status = pair_shared_meta[(a, b)]
        tensions[f"{a}__vs__{b}"] = {
            "is_independent_data": is_indep_data,
            "shared_inputs": shared_desc,
            "calibration_status": calib_status,
            "joint_0_0.5_1.5": t_all, "joint_nonforward_0.5_1.5": t_nf,
            "Ag_0_0.5_1.5": t_Ag, "Dg_0_0.5_1.5": t_Dg, "Dg_nonforward_0.5_1.5": t_Dg_nf,
            "pointwise_Z_Ag_0_0.5_1_1.5_2": z_pt_A,
            "pointwise_Z_Dg_0_0.5_1_1.5_2": z_pt_D,
            "pointwise_t_grid": [float(v) for v in T_GRID],
            "pointwise_diff_Ag": diff_A_all,
            "pointwise_err_Ag": err_A_all,
            "pointwise_diff_Dg": diff_D_all,
            "pointwise_err_Dg": err_D_all,
        }
        print(
            f"  {a:25s} vs {b:23s}: "
            f"Joint Z_indep={t_all['z_sigma']:.2f} (chi2/dof={t_all['chi2_per_dof']:.2f}, dof={t_all['dof']}), "
            f"NF={t_nf['z_sigma']:.2f}, Ag={t_Ag['z_sigma']:.2f}, Dg_nf={t_Dg_nf['z_sigma']:.2f} [{calib_status}]"
        )

    # Diagnostic summary 1: Multipole vs z-expansion (k_max=2..6 + monotonic k_max=4) NLO_GPD - hQCD differences & error inflation
    g_nlo_m = models_out["NLO_GPD_CT18_th30"]["gff"]
    g_hq_m = models_out["hQCD_marg_CT18_diptrip"]["gff"]
    zexp_diag = {
        "comparison_type": "descriptive_independent_posterior_comparison",
        "calibrated_significance": False,
        "shared_inputs": "25 GlueX+CLAS12 differential points (xi > 0.45) + CT18 A_g(0) prior",
        "note": (
            "Covariance-sum (Cov1 + Cov2) Mahalanobis indices and quadrature scales "
            "sqrt(sigma_NLO^2 + sigma_hQCD^2) omit cross-model data/prior covariance and are "
            "reported strictly as descriptive independent-posterior comparisons, not calibrated significances."
        ),
        "t_grid": [float(v) for v in T_GRID],
        "comparisons": [],
    }
    diag_pairs = [("multipole_diptrip", g_nlo_m, g_hq_m)]
    for idx_k, km in enumerate((2, 3, 4, 5, 6)):
        diag_pairs.append((f"zexp_k{km}", zexp_conv["NLO_GPD_CT18"][idx_k]["gff"], zexp_conv["hQCD_marg_CT18"][idx_k]["gff"]))
    diag_pairs.append(("zexp_k4_monotone_Ag", rz_nlo_mono4["gff"], rz_hq_mono4["gff"]))
    for lbl, ga, gb in diag_pairs:
        tm_all = mahalanobis_tension(ga["_mahal_mu"], ga["_mahal_cov"], gb["_mahal_mu"], gb["_mahal_cov"], rel_eig_tol=1e-2)
        tm_Ag = mahalanobis_tension(ga["_Ag_mahal_mu"], ga["_Ag_mahal_cov"], gb["_Ag_mahal_mu"], gb["_Ag_mahal_cov"], rel_eig_tol=1e-2)
        tm_Dg_nf = mahalanobis_tension(ga["_Dg_nf_mu"], ga["_Dg_nf_cov"], gb["_Dg_nf_mu"], gb["_Dg_nf_cov"], rel_eig_tol=1e-2)
        dA = [float(ga["Ag_mean"][i] - gb["Ag_mean"][i]) for i in range(len(T_GRID))]
        eA = [float(np.hypot(ga["Ag_std"][i], gb["Ag_std"][i])) for i in range(len(T_GRID))]
        zA = [float(dA[i] / eA[i]) for i in range(len(T_GRID))]
        dD = [float(ga["Dg_mean"][i] - gb["Dg_mean"][i]) for i in range(len(T_GRID))]
        eD = [float(np.hypot(ga["Dg_std"][i], gb["Dg_std"][i])) for i in range(len(T_GRID))]
        zD = [float(dD[i] / eD[i]) for i in range(len(T_GRID))]
        eA_mult = [float(np.hypot(g_nlo_m["Ag_std"][i], g_hq_m["Ag_std"][i])) for i in range(len(T_GRID))]
        eD_mult = [float(np.hypot(g_nlo_m["Dg_std"][i], g_hq_m["Dg_std"][i])) for i in range(len(T_GRID))]
        tol_scan = {}
        for tol_v in (1e-3, 1e-2, 2e-2, 5e-2):
            ts_j = mahalanobis_tension(ga["_mahal_mu"], ga["_mahal_cov"], gb["_mahal_mu"], gb["_mahal_cov"], rel_eig_tol=tol_v)
            tol_scan[f"{tol_v:.0e}"] = {"z_sigma": ts_j["z_sigma"], "dof": ts_j["dof"], "chi2_per_dof": ts_j["chi2_per_dof"]}
        zexp_diag["comparisons"].append({
            "label": lbl,
            "joint_Z": tm_all["z_sigma"], "joint_chi2_dof": tm_all["chi2_per_dof"], "joint_dof": tm_all["dof"],
            "joint_rel_eig_tol_scan": tol_scan,
            "Ag_Z": tm_Ag["z_sigma"], "Dg_nf_Z": tm_Dg_nf["z_sigma"],
            "Ag_NLO_std": ga["Ag_std"], "Ag_hQCD_std": gb["Ag_std"],
            "Dg_NLO_std": ga["Dg_std"], "Dg_hQCD_std": gb["Dg_std"],
            "diff_Ag": dA, "err_Ag": eA, "Z_Ag": zA,
            "diff_Dg": dD, "err_Dg": eD, "Z_Dg": zD,
            "err_inflation_Ag_vs_mult": [float(eA[i] / eA_mult[i]) for i in range(len(T_GRID))],
            "err_inflation_Dg_vs_mult": [float(eD[i] / eD_mult[i]) for i in range(len(T_GRID))],
            "nlo_Ag_err_ratio_vs_mult": [float(ga["Ag_std"][i] / g_nlo_m["Ag_std"][i]) for i in range(len(T_GRID))],
            "hqcd_Ag_err_ratio_vs_mult": [float(gb["Ag_std"][i] / g_hq_m["Ag_std"][i]) for i in range(len(T_GRID))],
        })
    results["zexp_vs_multipole_diagnostic"] = zexp_diag

    # Diagnostic summary 2: 2x2 factorial hQCD vs Hackett24_zexp decomposition (fixed vs free N*e x tripole vs dipole A_g)
    hqcd_decomp = []
    for mk, ne_mode, ag_form in (
        ("hQCD_fixed_CT18_trip", "fixed_2.549", "tripole"),
        ("hQCD_fixed_CT18_diptrip", "fixed_2.549", "dipole"),
        ("hQCD_marg_CT18_trip", "free", "tripole"),
        ("hQCD_marg_CT18_diptrip", "free", "dipole"),
    ):
        t_rec = tensions[f"{mk}__vs__Hackett24_zexp"]
        pm = models_out[mk]["params"]
        hqcd_decomp.append({
            "model": mk,
            "norm_ne_mode": ne_mode,
            "Ag_form": ag_form,
            "norm_ne_mean": float(pm["norm_ne"]["mean"]) if "norm_ne" in pm else 2.549,
            "norm_ne_std": float(pm["norm_ne"]["std"]) if "norm_ne" in pm else 0.0,
            "chi2_exp_per_pt": models_out[mk]["chi2_exp_per_pt"],
            "Dg_nf_Z": t_rec["Dg_nonforward_0.5_1.5"]["z_sigma"],
            "Dg_nf_chi2_dof": t_rec["Dg_nonforward_0.5_1.5"]["chi2_per_dof"],
            "NF_Z": t_rec["joint_nonforward_0.5_1.5"]["z_sigma"],
            "Joint_Z": t_rec["joint_0_0.5_1.5"]["z_sigma"],
            "Joint_dof": t_rec["joint_0_0.5_1.5"]["dof"],
            "pointwise_Z_Dg_0_0.5_1_1.5_2": t_rec["pointwise_Z_Dg_0_0.5_1_1.5_2"],
            "diff_Dg_0.5": [t_rec["pointwise_diff_Dg"][2], t_rec["pointwise_err_Dg"][2]],
            "diff_Dg_1.0": [t_rec["pointwise_diff_Dg"][4], t_rec["pointwise_err_Dg"][4]],
        })
    results["hqcd_norm_shape_decomposition"] = hqcd_decomp

    # Diagnostic summary 3: Sampler-independent Laplace-Hessian & exact profile-likelihood verification for hQCD D_g(-0.5)
    print("\n[Stage 6a] Running sampler-independent Laplace-Hessian & exact profile-likelihood checks for hQCD...")
    mt_h, eg_h, y_h, stat_h, syst_h, dsid_h = exp["mt"], exp["eg"], exp["y"], exp["stat"], exp["syst"], exp["dsid"]
    clas_pt_h = np.sqrt(np.maximum(syst_h**2 - (0.1113 * y_h) ** 2, 0.0))
    err_h = np.where(dsid_h == 0, np.hypot(stat_h, syst_h), np.hypot(stat_h, clas_pt_h))
    hackett_dg05 = float(lat_summary_z["Dg_mean"][2])
    laplace_prof = []
    for mk_lp, mtype_lp, pA_lp in (
        ("hQCD_fixed_CT18_trip", "hQCD_fixed", 3),
        ("hQCD_fixed_CT18_diptrip", "hQCD_fixed", 2),
        ("hQCD_marg_CT18_trip", "hQCD_marg", 3),
        ("hQCD_marg_CT18_diptrip", "hQCD_marg", 2),
        ("hQCD_mz19_CT18_diptrip", "hQCD_mz19_marg", 2),
    ):
        is_m_lp = (mtype_lp != "hQCD_fixed")
        var_lp = "mz19" if mtype_lp == "hQCD_mz19_marg" else "mz22"
        pm_lp = models_out[mk_lp]["params"]
        if is_m_lp:
            xs_lp = np.array([pm_lp["Ag0"]["map"], pm_lp["mA"]["map"], pm_lp["Cg0"]["map"], pm_lp["mC"]["map"], pm_lp["norm_ne"]["map"], pm_lp["n_gluex"]["map"], pm_lp["n_clas12"]["map"]])
            b_lp = [(0.15, 0.75), (0.6, 4.0), (-3.5, 1.5), (0.45, 3.5), (5.0, 60.0) if var_lp == "mz19" else (0.5, 8.0), (0.4, 1.8), (0.5, 1.6)]
        else:
            xs_lp = np.array([pm_lp["Ag0"]["map"], pm_lp["mA"]["map"], pm_lp["Cg0"]["map"], pm_lp["mC"]["map"], pm_lp["n_gluex"]["map"], pm_lp["n_clas12"]["map"]])
            b_lp = [(0.15, 0.75), (0.6, 4.0), (-3.5, 1.5), (0.45, 3.5), (0.4, 1.8), (0.5, 1.6)]

        def _neg_lp_hq(x, is_m=is_m_lp, var=var_lp, pA_v=pA_lp):
            Ag0, mA, Cg0, mC = x[0], x[1], x[2], x[3]
            ne = x[4] if is_m else 2.549
            ng, nc = (x[5], x[6]) if is_m else (x[4], x[5])
            pr = dsig_hqcd(eg_h, mt_h, multipole_ff(mt_h, Ag0, mA, pA_v), multipole_ff(mt_h, Cg0, mC, 3), Ag0, norm_ne=ne, variant=var) * np.where(dsid_h == 0, ng, nc)
            lp_v = -0.5 * ((Ag0 - 0.414) / 0.008) ** 2 - 0.5 * (((ng - 1.0) / 0.195) ** 2 + ((nc - 1.0) / 0.1113) ** 2) - 0.5 * np.sum(((pr - y_h) / err_h) ** 2)
            return float(-lp_v)

        opt_lp = minimize(_neg_lp_hq, xs_lp, method="L-BFGS-B", bounds=b_lp, options={"ftol": 1e-13, "gtol": 1e-9})
        xm_lp, fm_lp = opt_lp.x, float(opt_lp.fun)
        nd_lp = len(xm_lp)
        eps_lp = 1e-4 * np.maximum(np.abs(xm_lp), 0.1)
        H_lp = np.zeros((nd_lp, nd_lp))
        for i in range(nd_lp):
            ei = np.zeros(nd_lp); ei[i] = eps_lp[i]
            H_lp[i, i] = (_neg_lp_hq(xm_lp + ei) - 2.0 * fm_lp + _neg_lp_hq(xm_lp - ei)) / (eps_lp[i] ** 2)
            for j in range(i + 1, nd_lp):
                ej = np.zeros(nd_lp); ej[j] = eps_lp[j]
                H_lp[i, j] = H_lp[j, i] = (_neg_lp_hq(xm_lp + ei + ej) - _neg_lp_hq(xm_lp + ei - ej) - _neg_lp_hq(xm_lp - ei + ej) + _neg_lp_hq(xm_lp - ei - ej)) / (4.0 * eps_lp[i] * eps_lp[j])
        cov_lp = np.linalg.inv(H_lp)

        def _dg_tv(x, tv):
            return 4.0 * x[2] / (1.0 + tv / (x[3] ** 2)) ** 3

        def _lap_sig(tv):
            g_v = np.zeros(nd_lp)
            for i in range(nd_lp):
                ei = np.zeros(nd_lp); ei[i] = eps_lp[i]
                g_v[i] = (_dg_tv(xm_lp + ei, tv) - _dg_tv(xm_lp - ei, tv)) / (2.0 * eps_lp[i])
            return float(np.sqrt(g_v @ cov_lp @ g_v))

        dg05_map = float(_dg_tv(xm_lp, 0.5))
        s05_lap = _lap_sig(0.5)
        s10_lap = _lap_sig(1.0)

        def _prof_dg05(target_dg, is_m=is_m_lp, bnds=b_lp, xm=xm_lp, fm=fm_lp, nd=nd_lp):
            idx_k = [0, 1, 3] + ([4, 5, 6] if is_m else [4, 5])
            x0_p = xm[idx_k]
            bp = [bnds[i] for i in idx_k]
            def _fp(xp):
                mC = xp[2]
                Cg0 = (target_dg / 4.0) * (1.0 + 0.5 / (mC ** 2)) ** 3
                if Cg0 < -3.5 or Cg0 > 1.5:
                    return 1e12 + 1e4 * abs(Cg0)
                xf = np.empty(nd)
                xf[0], xf[1], xf[2], xf[3] = xp[0], xp[1], Cg0, mC
                if is_m:
                    xf[4], xf[5], xf[6] = xp[3], xp[4], xp[5]
                else:
                    xf[4], xf[5] = xp[3], xp[4]
                return _neg_lp_hq(xf)
            best_v = 1e30
            for mC_t in (0.7, 1.1, 1.5, 2.2):
                xt = x0_p.copy(); xt[2] = mC_t
                rp = minimize(_fp, xt, method="L-BFGS-B", bounds=bp)
                if rp.fun < best_v:
                    best_v = float(rp.fun)
            return float(2.0 * (best_v - fm))

        dchi2_hack = _prof_dg05(hackett_dg05)
        grid_dg = np.linspace(dg05_map - 0.35, min(-0.05, dg05_map + 0.45), 41)
        dchi2_arr = np.array([_prof_dg05(v) for v in grid_dg])
        left_g = grid_dg[grid_dg <= dg05_map]; d_l = dchi2_arr[grid_dg <= dg05_map]
        right_g = grid_dg[grid_dg >= dg05_map]; d_r = dchi2_arr[grid_dg >= dg05_map]
        lo_1s = float(np.interp(1.0, d_l[::-1], left_g[::-1])) if np.max(d_l) >= 1.0 else float(left_g[0])
        hi_1s = float(np.interp(1.0, d_r, right_g)) if np.max(d_r) >= 1.0 else float(right_g[-1])
        s05_prof = 0.5 * (hi_1s - lo_1s)
        g_mc = models_out[mk_lp]["gff"]
        laplace_prof.append({
            "model": mk_lp,
            "Dg05_map": dg05_map,
            "Dg05_mcmc_mean": float(g_mc["Dg_mean"][2]),
            "sigma_Dg05_mcmc": float(g_mc["Dg_std"][2]),
            "sigma_Dg05_laplace_hessian": s05_lap,
            "sigma_Dg05_profile_1s": s05_prof,
            "profile_1s_interval": [lo_1s, hi_1s],
            "sigma_Dg10_mcmc": float(g_mc["Dg_std"][4]),
            "sigma_Dg10_laplace_hessian": s10_lap,
            "profile_delta_chi2_at_hackett_Dg05": dchi2_hack,
            "profile_sqrt_delta_chi2_at_hackett": float(np.sqrt(max(dchi2_hack, 0.0))),
        })
        print(
            f"  {mk_lp:24s}: sig(Dg(-0.5)) MCMC={g_mc['Dg_std'][2]:.4f} vs Hessian={s05_lap:.4f} vs Profile={s05_prof:.4f} | "
            f"Profile Delta_chi2 at Hackett={dchi2_hack:.2f} ({np.sqrt(max(dchi2_hack, 0.0)):.2f}s)"
        )
    results["hqcd_laplace_profile_verification"] = laplace_prof

    # 6a2. Admissible Hackett Lattice Correlation Sensitivity Audit (z-expansion & dipole)
    print("\n[Stage 6a2] Auditing Hackett lattice parameter correlations across all admissible PSD matrices...")
    h_z = raw["lattice_hackett_2024"]["z_expansion_kmax2"]
    h_d = raw["lattice_hackett_2024"]["dipole"]
    z_g_lat = z_variable(T_GRID, mpi=MPI_HACKETT, t_max_opt=2.0)
    z0_lat = float(z_g_lat[0])
    V_lat = np.vstack([np.ones_like(z_g_lat), z_g_lat, z_g_lat**2])  # (3, len(T_GRID))

    def _enumerate_admissible_zexp(key: str, grid_n: int = 61, include_rounding: bool = False):
        zp = h_z[key]
        a0_m, s0 = zp["a0"]; a1_m, s1 = zp["a1"]; a2_m, s2 = zp["a2"]
        sf0 = zp["F0_tableI"][1]
        mu = a0_m + a1_m * z_g_lat + a2_m * (z_g_lat**2)
        if include_rounding and key in ("Dg", "Dq"):
            sf_vals = [sf0 - 0.005, sf0, sf0 + 0.005]
            s2_vals = [s2 - 0.05, s2, s2 + 0.05] if key == "Dg" else [s2]
        elif include_rounding:
            sf_vals = [sf0 - 0.0005, sf0, sf0 + 0.0005]
            s2_vals = [s2]
        else:
            sf_vals = [sf0]
            s2_vals = [s2]
        grid = np.linspace(-0.99, 0.99, grid_n)
        out_c = []
        for s2v in s2_vals:
            var_indep = s0**2 + (z0_lat * s1) ** 2 + (z0_lat**2 * s2v) ** 2
            denom = 2.0 * (z0_lat**3) * s1 * s2v
            for sf_t in sf_vals:
                for r01 in grid:
                    for r02 in grid:
                        lhs = sf_t**2 - var_indep - 2.0 * z0_lat * s0 * s1 * r01 - 2.0 * (z0_lat**2) * s0 * s2v * r02
                        r12 = lhs / denom
                        if abs(r12) <= 0.999:
                            det = 1.0 + 2.0 * r01 * r02 * r12 - r01**2 - r02**2 - r12**2
                            if det >= 1e-7:
                                R = np.array([[1.0, r01, r02], [r01, 1.0, r12], [r02, r12, 1.0]])
                                D = np.diag([s0, s1, s2v])
                                S = D @ R @ D
                                out_c.append((float(r01), float(r02), float(r12), float(s2v), V_lat.T @ S @ V_lat, S))
        return mu, out_c

    mu_A_lat, adm_A_ex = _enumerate_admissible_zexp("Ag", grid_n=45, include_rounding=False)
    mu_D_lat, adm_D_ex = _enumerate_admissible_zexp("Dg", grid_n=91, include_rounding=False)
    _, adm_D_rd = _enumerate_admissible_zexp("Dg", grid_n=41, include_rounding=True)
    # Exact PSD helpers for continuous Nelder-Mead polishing (guarantees exact nested superset bounds!)
    zp_D = h_z["Dg"]
    s0_D, s1_D, s2_D = zp_D["a0"][1], zp_D["a1"][1], zp_D["a2"][1]
    sf0_D = zp_D["F0_tableI"][1]

    def _solve_r12_D(r01, r02, sft=sf0_D, s2v=s2_D):
        vi = s0_D**2 + (z0_lat * s1_D) ** 2 + (z0_lat**2 * s2v) ** 2
        dn = 2.0 * (z0_lat**3) * s1_D * s2v
        return (sft**2 - vi - 2.0 * z0_lat * s0_D * s1_D * r01 - 2.0 * (z0_lat**2) * s0_D * s2v * r02) / dn

    def _is_psd_3(r01, r02, r12, eps=1e-9):
        if max(abs(r01), abs(r02), abs(r12)) >= 1.0 - 1e-7:
            return False
        return (1.0 + 2.0 * r01 * r02 * r12 - r01**2 - r02**2 - r12**2) >= eps

    def _r12_from_u(r01, r02, u):
        return r01 * r02 + u * np.sqrt(max(0.0, (1.0 - r01**2) * (1.0 - r02**2)))

    def _u_from_r(r01, r02, r12):
        den = np.sqrt(max(1e-18, (1.0 - r01**2) * (1.0 - r02**2)))
        return float(np.clip((r12 - r01 * r02) / den, -0.999, 0.999))

    def _cov_D_from_r(r01, r02, r12, s2v=s2_D):
        R = np.array([[1.0, r01, r02], [r01, 1.0, r12], [r02, r12, 1.0]])
        Dm = np.diag([s0_D, s1_D, s2v])
        return V_lat.T @ (Dm @ R @ Dm) @ V_lat

    # Unconstrained PSD grid via exact Cholesky-angle parametrization (r01, r02, u) in [-0.98, 0.98]^3
    adm_D_uncon = []
    g3_u = np.linspace(-0.98, 0.98, 21)
    for r01 in g3_u:
        for r02 in g3_u:
            for u_v in g3_u:
                r12 = _r12_from_u(r01, r02, u_v)
                if _is_psd_3(r01, r02, r12):
                    adm_D_uncon.append((float(r01), float(r02), float(u_v), _cov_D_from_r(r01, r02, r12, s2_D)))

    # Summarize Hackett Dg(t) and Ag(t) std & corr ranges across admissible exact Table-I matrices
    Dg_stds_ex = np.array([np.sqrt(np.maximum(np.diag(c[4]), 0.0)) for c in adm_D_ex])
    Dg_corr_05_15 = np.array([c[4][2, 5] / np.sqrt(c[4][2, 2] * c[4][5, 5]) for c in adm_D_ex])
    Ag_stds_ex = np.array([np.sqrt(np.maximum(np.diag(c[4]), 0.0)) for c in adm_A_ex])
    Ag_corr_05_15 = np.array([c[4][2, 5] / np.sqrt(c[4][2, 2] * c[4][5, 5]) for c in adm_A_ex])

    # Default assumed Dg covariance (rho01=0, rho02=0, rho12=-0.95) and uncorrelated R=I
    cov_D_def = _cov_D_from_r(0.0, 0.0, -0.95, s2_D)
    cov_D_indep = _cov_D_from_r(0.0, 0.0, 0.0, s2_D)

    idx_m_l = [0, 2, 5]   # -t = 0.0, 0.5, 1.5
    idx_nf_l = [2, 5]     # -t = 0.5, 1.5
    mu_lat_joint = np.concatenate([mu_A_lat[idx_m_l], mu_D_lat[idx_m_l]])
    mu_lat_nf = np.concatenate([mu_A_lat[idx_nf_l], mu_D_lat[idx_nf_l]])

    # Dipole Dg uncertainty vs rho(alpha, Lambda)
    alp_d, salp_d = h_d["Dg"]["alpha"], h_d["Dg"]["alpha_err"]
    lam_d, slam_d = h_d["Dg"]["Lambda"], h_d["Dg"]["Lambda_err"]
    mu_D_dip = alp_d / (1.0 + T_GRID / (lam_d**2)) ** 2
    dF_da_d = 1.0 / (1.0 + T_GRID / (lam_d**2)) ** 2
    dF_dl_d = 4.0 * alp_d * T_GRID / (lam_d**3 * (1.0 + T_GRID / (lam_d**2)) ** 3)
    dipole_rho_scan = {}
    for rho_d in (0.0, 0.50, 0.85, 0.90, 0.95):
        std_d = np.sqrt(np.maximum((dF_da_d * salp_d) ** 2 + (dF_dl_d * slam_d) ** 2 + 2.0 * rho_d * dF_da_d * dF_dl_d * salp_d * slam_d, 0.0))
        dipole_rho_scan[f"{rho_d:.2f}"] = {"mean": mu_D_dip.tolist(), "linear_std": std_d.tolist()}

    rng_corr = np.random.default_rng(202607)
    corr_sens_models = []
    for mk_c in (
        "hQCD_fixed_CT18_trip",
        "hQCD_fixed_CT18_diptrip",
        "hQCD_marg_CT18_trip",
        "hQCD_marg_CT18_diptrip",
        "hQCD_mz19_CT18_diptrip",
        "hQCD_marg_ETMC26",
        "LO_GPD_CT18_trip",
        "NLO_GPD_CT18_th30",
    ):
        gm = models_out[mk_c]["gff"]
        mu_m_nf = gm["_Dg_nf_mu"]; cov_m_nf = gm["_Dg_nf_cov"]
        m05, e05 = gm["Dg_mean"][2], gm["Dg_std"][2]
        m10, e10 = gm["Dg_mean"][4], gm["Dg_std"][4]
        m15, e15 = gm["Dg_mean"][5], gm["Dg_std"][5]

        def _eval_dgnf_r(r01, r02, r12, s2v=s2_D):
            ct = _cov_D_from_r(r01, r02, r12, s2v)
            return mahalanobis_tension(mu_m_nf, cov_m_nf, mu_D_lat[idx_nf_l], ct[np.ix_(idx_nf_l, idx_nf_l)], rel_eig_tol=1e-2)["z_sigma"]

        # 1. Exact Table-I admissible scan + continuous Nelder-Mead polishing
        dgnf_ex_list = []
        z05_ex, z10_ex, z15_ex = [], [], []
        for r01, r02, r12, _, ct, _ in adm_D_ex:
            zv = mahalanobis_tension(mu_m_nf, cov_m_nf, mu_D_lat[idx_nf_l], ct[np.ix_(idx_nf_l, idx_nf_l)], rel_eig_tol=1e-2)["z_sigma"]
            dgnf_ex_list.append((zv, r01, r02, r12))
            z05_ex.append(float((m05 - mu_D_lat[2]) / np.hypot(e05, np.sqrt(ct[2, 2]))))
            z10_ex.append(float((m10 - mu_D_lat[4]) / np.hypot(e10, np.sqrt(ct[4, 4]))))
            z15_ex.append(float((m15 - mu_D_lat[5]) / np.hypot(e15, np.sqrt(ct[5, 5]))))
        dgnf_ex_list.sort(key=lambda x: x[0])

        def _polish_ex(sign, seeds):
            bv = seeds[0][0] * sign; br = seeds[0][1:]
            def _obj(u):
                r01, r02 = float(u[0]), float(u[1])
                r12 = _solve_r12_D(r01, r02, sf0_D, s2_D)
                if not _is_psd_3(r01, r02, r12):
                    return 1e6
                return sign * _eval_dgnf_r(r01, r02, r12, s2_D)
            for _, r01, r02, _ in seeds[:4]:
                ro = minimize(_obj, [r01, r02], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5, "maxiter": 400})
                if ro.fun < bv:
                    r12p = _solve_r12_D(ro.x[0], ro.x[1], sf0_D, s2_D)
                    if _is_psd_3(ro.x[0], ro.x[1], r12p):
                        bv = float(ro.fun); br = (float(ro.x[0]), float(ro.x[1]), float(r12p))
            return float(sign * bv), br

        ex_min, r_ex_min = _polish_ex(+1.0, dgnf_ex_list)
        ex_max, r_ex_max = _polish_ex(-1.0, dgnf_ex_list[::-1])
        ct_ex_min = _cov_D_from_r(*r_ex_min, s2_D)
        ct_ex_max = _cov_D_from_r(*r_ex_max, s2_D)

        # 2. Rounded Table-I + s2 rounding scan (strictly seeded with exact optima!) + 4D continuous polish
        rd_pts = [
            (ex_min, r_ex_min[0], r_ex_min[1], sf0_D, s2_D),
            (ex_max, r_ex_max[0], r_ex_max[1], sf0_D, s2_D),
        ]
        for r01, r02, r12, s2v, ct, _ in adm_D_rd:
            zv = mahalanobis_tension(mu_m_nf, cov_m_nf, mu_D_lat[idx_nf_l], ct[np.ix_(idx_nf_l, idx_nf_l)], rel_eig_tol=1e-2)["z_sigma"]
            # Reconstruct exact sf_t from ct[0, 0]
            rd_pts.append((zv, r01, r02, float(np.sqrt(max(ct[0, 0], 1e-12))), s2v))
        rd_pts.sort(key=lambda x: x[0])

        def _polish_rd(sign, seeds):
            bv = seeds[0][0] * sign
            def _obj(u):
                r01, r02, sft, s2v = float(u[0]), float(u[1]), float(u[2]), float(u[3])
                if not (sf0_D - 0.005 <= sft <= sf0_D + 0.005 and s2_D - 0.05 <= s2v <= s2_D + 0.05):
                    return 1e6
                r12 = _solve_r12_D(r01, r02, sft, s2v)
                if not _is_psd_3(r01, r02, r12):
                    return 1e6
                return sign * _eval_dgnf_r(r01, r02, r12, s2v)
            for _, r01, r02, sft, s2v in seeds[:4]:
                ro = minimize(_obj, [r01, r02, sft, s2v], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5, "maxiter": 500})
                if ro.fun < bv:
                    r12p = _solve_r12_D(ro.x[0], ro.x[1], ro.x[2], ro.x[3])
                    if (sf0_D - 0.005 <= ro.x[2] <= sf0_D + 0.005 and s2_D - 0.05 <= ro.x[3] <= s2_D + 0.05 and _is_psd_3(ro.x[0], ro.x[1], r12p)):
                        bv = float(ro.fun)
            return float(sign * bv)

        rd_min = min(ex_min, _polish_rd(+1.0, rd_pts))
        rd_max = max(ex_max, _polish_rd(-1.0, rd_pts[::-1]))

        # 3. Unconstrained PSD scan (exact s0, s1, s2; relaxing Table I; strictly seeded with exact optima!) + 3D continuous polish
        un_pts = [
            (ex_min, r_ex_min[0], r_ex_min[1], _u_from_r(*r_ex_min)),
            (ex_max, r_ex_max[0], r_ex_max[1], _u_from_r(*r_ex_max)),
        ]
        for r01, r02, u_v, ct in adm_D_uncon:
            zv = mahalanobis_tension(mu_m_nf, cov_m_nf, mu_D_lat[idx_nf_l], ct[np.ix_(idx_nf_l, idx_nf_l)], rel_eig_tol=1e-2)["z_sigma"]
            un_pts.append((zv, r01, r02, u_v))
        un_pts.sort(key=lambda x: x[0])

        def _polish_un(sign, seeds):
            bv = seeds[0][0] * sign
            def _obj(u):
                r01, r02, uv = float(u[0]), float(u[1]), float(u[2])
                if max(abs(r01), abs(r02), abs(uv)) >= 0.9995:
                    return 1e6
                r12 = _r12_from_u(r01, r02, uv)
                if not _is_psd_3(r01, r02, r12):
                    return 1e6
                return sign * _eval_dgnf_r(r01, r02, r12, s2_D)
            for _, r01, r02, uv in seeds[:4]:
                ro = minimize(_obj, [r01, r02, uv], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5, "maxiter": 500})
                if ro.fun < bv:
                    r12p = _r12_from_u(ro.x[0], ro.x[1], ro.x[2])
                    if max(abs(ro.x[0]), abs(ro.x[1]), abs(ro.x[2])) < 0.9995 and _is_psd_3(ro.x[0], ro.x[1], r12p):
                        bv = float(ro.fun)
            return float(sign * bv)

        un_min = min(ex_min, _polish_un(+1.0, un_pts))
        un_max = max(ex_max, _polish_un(-1.0, un_pts[::-1]))
        assert rd_min <= ex_min + 1e-9 and ex_max <= rd_max + 1e-9, f"Nested rounded failed for {mk_c}"
        assert un_min <= ex_min + 1e-9 and ex_max <= un_max + 1e-9, f"Nested unconPSD failed for {mk_c}"

        z_dgnf_def = mahalanobis_tension(mu_m_nf, cov_m_nf, mu_D_lat[idx_nf_l], cov_D_def[np.ix_(idx_nf_l, idx_nf_l)], rel_eig_tol=1e-2)["z_sigma"]
        z_dgnf_indep = mahalanobis_tension(mu_m_nf, cov_m_nf, mu_D_lat[idx_nf_l], cov_D_indep[np.ix_(idx_nf_l, idx_nf_l)], rel_eig_tol=1e-2)["z_sigma"]

        # Joint & NF scans (only for Hackett24_zexp comparisons; for hQCD_marg_ETMC26, Ag is compared vs ETMC26_Ag0_HShape so report Dg_nf only)
        joint_block_rng, nf_block_rng = None, None
        joint_cross_rng, nf_cross_rng = None, None
        if mk_c != "hQCD_marg_ETMC26":
            jb, nfb, jc, nfc = [], [], [], []
            for _ in range(1500):
                cA = adm_A_ex[int(rng_corr.integers(len(adm_A_ex)))]
                cD = adm_D_ex[int(rng_corr.integers(len(adm_D_ex)))]
                SA, SD = cA[5], cD[5]
                C_j = np.zeros((6, 6)); C_j[:3, :3] = cA[4][np.ix_(idx_m_l, idx_m_l)]; C_j[3:, 3:] = cD[4][np.ix_(idx_m_l, idx_m_l)]
                C_nf = np.zeros((4, 4)); C_nf[:2, :2] = cA[4][np.ix_(idx_nf_l, idx_nf_l)]; C_nf[2:, 2:] = cD[4][np.ix_(idx_nf_l, idx_nf_l)]
                jb.append(mahalanobis_tension(gm["_mahal_mu"], gm["_mahal_cov"], mu_lat_joint, C_j, rel_eig_tol=1e-2)["z_sigma"])
                nfb.append(mahalanobis_tension(gm["_mahal_nf_mu"], gm["_mahal_nf_cov"], mu_lat_nf, C_nf, rel_eig_tol=1e-2)["z_sigma"])
                # Valid 6x6 PSD cross-block S_AD = L_A @ K @ L_D^T with ||K||_2 <= 0.95
                LA = np.linalg.cholesky(SA + 1e-12 * np.eye(3))
                LD = np.linalg.cholesky(SD + 1e-12 * np.eye(3))
                u_k, _, vt_k = np.linalg.svd(rng_corr.normal(size=(3, 3)))
                K_mat = u_k @ np.diag(rng_corr.uniform(0.0, 0.95, size=3)) @ vt_k
                SAD = LA @ K_mat @ LD.T
                C_AD_m = V_lat[:, idx_m_l].T @ SAD @ V_lat[:, idx_m_l]
                C_AD_nf = V_lat[:, idx_nf_l].T @ SAD @ V_lat[:, idx_nf_l]
                C_jc = C_j.copy(); C_jc[:3, 3:] = C_AD_m; C_jc[3:, :3] = C_AD_m.T
                C_nfc = C_nf.copy(); C_nfc[:2, 2:] = C_AD_nf; C_nfc[2:, :2] = C_AD_nf.T
                jc.append(mahalanobis_tension(gm["_mahal_mu"], gm["_mahal_cov"], mu_lat_joint, C_jc, rel_eig_tol=1e-2)["z_sigma"])
                nfc.append(mahalanobis_tension(gm["_mahal_nf_mu"], gm["_mahal_nf_cov"], mu_lat_nf, C_nfc, rel_eig_tol=1e-2)["z_sigma"])
            joint_block_rng = [float(min(jb)), float(max(jb))]
            nf_block_rng = [float(min(nfb)), float(max(nfb))]
            joint_cross_rng = [float(min(min(jb), min(jc))), float(max(max(jb), max(jc)))]
            nf_cross_rng = [float(min(min(nfb), min(nfc))), float(max(max(nfb), max(nfc)))]

        # Dipole Dg pointwise comparison at -t = 0.5 and 1.0 GeV^2 across rho(alpha, Lambda)
        dip_z = {}
        for rho_k, drec in dipole_rho_scan.items():
            sd_d = drec["linear_std"]
            dip_z[rho_k] = {
                "Z_Dg_0.5": float((m05 - mu_D_dip[2]) / np.hypot(e05, sd_d[2])),
                "Z_Dg_1.0": float((m10 - mu_D_dip[4]) / np.hypot(e10, sd_d[4])),
            }

        rec_c = {
            "model": mk_c,
            "Dg_nf_assumed_default": float(z_dgnf_def),
            "Dg_nf_uncorrelated_R_I_note_fails_tableI": float(z_dgnf_indep),
            "Dg_nf_admissible_exact_tableI_range": [ex_min, ex_max],
            "Dg_nf_admissible_min_corr": {"rho01": r_ex_min[0], "rho02": r_ex_min[1], "rho12": r_ex_min[2], "sig05": float(np.sqrt(ct_ex_min[2, 2])), "sig15": float(np.sqrt(ct_ex_min[5, 5]))},
            "Dg_nf_admissible_max_corr": {"rho01": r_ex_max[0], "rho02": r_ex_max[1], "rho12": r_ex_max[2], "sig05": float(np.sqrt(ct_ex_max[2, 2])), "sig15": float(np.sqrt(ct_ex_max[5, 5]))},
            "Dg_nf_admissible_rounded_range": [rd_min, rd_max],
            "Dg_nf_unconstrained_psd_range": [un_min, un_max],
            "Z_Dg_0.5_admissible_range": [float(min(z05_ex)), float(max(z05_ex))],
            "Z_Dg_1.0_admissible_range": [float(min(z10_ex)), float(max(z10_ex))],
            "Z_Dg_1.5_admissible_range": [float(min(z15_ex)), float(max(z15_ex))],
            "NF_block_diag_admissible_range": nf_block_rng,
            "NF_with_cross_GFF_admissible_range": nf_cross_rng,
            "Joint_block_diag_admissible_range": joint_block_rng,
            "Joint_with_cross_GFF_admissible_range": joint_cross_rng,
            "vs_hackett_dipole_by_rho": dip_z,
        }
        corr_sens_models.append(rec_c)
        print(
            f"  {mk_c:24s}: Dg_nf default={z_dgnf_def:.2f} | adm_exact=[{ex_min:.2f}, {ex_max:.2f}] "
            f"| adm_round=[{rd_min:.2f}, {rd_max:.2f}] | uncon=[{un_min:.2f}, {un_max:.2f}] | Z(0.5)=[{min(z05_ex):.2f}, {max(z05_ex):.2f}]"
        )

    # Also test BOTH Joint_NLO_ETMC_HShape and Joint_NLO_HackettFull under the conservative max-variance admissible lattice correlations
    cD_cons = adm_D_ex[int(np.argmax(Dg_stds_ex[:, 5]))]
    cA_cons = adm_A_ex[int(np.argmax(Ag_stds_ex[:, 5]))]
    lat_cons = hackett_lattice_curves(
        raw, T_GRID, n_mc=8000, seed=101,
        zexp_corr_override={"Dg": (cD_cons[0], cD_cons[1], cD_cons[2]), "Ag": (cA_cons[0], cA_cons[1], cA_cons[2])},
    )
    def _make_lat_lik_cons(shape_only=True, aq_shape_only=True, use_anchor_prior=True):
        obj_c = {
            "t_lat": t_lat_pts,
            "rescale_shape_only": shape_only,
            "rescale_Aq_shape_only": aq_shape_only,
            "use_anchor_prior": use_anchor_prior,
        }
        for key_l in ("Ag", "Aq", "Dg", "Dq"):
            samp_c = lat_cons[key_l]["zexp_samples"][:, t_lat_idx]
            if (shape_only and key_l == "Ag") or (aq_shape_only and key_l == "Aq"):
                samp_c = samp_c / lat_cons[key_l]["zexp_samples"][:, 0:1]
            mu_c = np.mean(samp_c, axis=0)
            cov_c = np.cov(samp_c, rowvar=False)
            ev_c, eu_c = np.linalg.eigh(cov_c)
            kp_c = ev_c > 1e-6 * np.max(ev_c)
            obj_c[f"{key_l}_mu"] = mu_c
            obj_c[f"{key_l}_icov"] = (eu_c[:, kp_c] / ev_c[kp_c]) @ eu_c[:, kp_c].T
        return obj_c

    joint_etmc_cons = run_multipole_fit(
        exp, "NLO_GPD", ANCHORS["ETMC26"], pA=2, pC=3, xi_min=0.45, mu_f=1.5,
        th_err_dsig=0.30, use_corr_norm=True, joint_hackett_shape=_make_lat_lik_cons(True, True, True),
        n_walkers=32, n_chains=4, n_burn=1400, n_steps=2000, seed=30,
    )
    joint_hack_cons = run_multipole_fit(
        exp, "NLO_GPD", ANCHORS["Hackett24"], pA=2, pC=3, xi_min=0.45, mu_f=1.5,
        th_err_dsig=0.30, use_corr_norm=True, joint_hackett_shape=_make_lat_lik_cons(False, True, False),
        n_walkers=32, n_chains=4, n_burn=1400, n_steps=2000, seed=29,
    )
    print(
        f"  Joint_NLO_ETMC_HShape (conservative lat corr): chi2/N={joint_etmc_cons['chi2_exp_per_pt']:.2f}, "
        f"Ag(0)={joint_etmc_cons['gff']['Ag_mean'][0]:.3f}({joint_etmc_cons['gff']['Ag_std'][0]:.3f}), "
        f"mA={joint_etmc_cons['params']['mA']['mean']:.3f}({joint_etmc_cons['params']['mA']['std']:.3f}), "
        f"Dg(-0.5)={joint_etmc_cons['gff']['Dg_mean'][2]:+.3f}({joint_etmc_cons['gff']['Dg_std'][2]:.3f})"
    )
    print(
        f"  Joint_NLO_HackettFull (conservative lat corr): chi2/N={joint_hack_cons['chi2_exp_per_pt']:.2f}, "
        f"Ag(0)={joint_hack_cons['gff']['Ag_mean'][0]:.3f}({joint_hack_cons['gff']['Ag_std'][0]:.3f}), "
        f"mA={joint_hack_cons['params']['mA']['mean']:.3f}({joint_hack_cons['params']['mA']['std']:.3f}), "
        f"Dg(-0.5)={joint_hack_cons['gff']['Dg_mean'][2]:+.3f}({joint_hack_cons['gff']['Dg_std'][2]:.3f})"
    )

    results["hackett_correlation_sensitivity"] = {
        "n_admissible_exact_Dg": len(adm_D_ex),
        "n_admissible_rounded_Dg": len(adm_D_rd),
        "n_admissible_exact_Ag": len(adm_A_ex),
        "continuous_psd_polishing": True,
        "t_grid": [float(v) for v in T_GRID],
        "z_grid": [float(v) for v in z_g_lat],
        "Dg_admissible_std_min": Dg_stds_ex.min(axis=0).tolist(),
        "Dg_admissible_std_max": Dg_stds_ex.max(axis=0).tolist(),
        "Dg_admissible_corr_0.5_1.5_range": [float(Dg_corr_05_15.min()), float(Dg_corr_05_15.max())],
        "Dg_assumed_default_std": np.sqrt(np.diag(cov_D_def)).tolist(),
        "Dg_assumed_default_corr_0.5_1.5": float(cov_D_def[2, 5] / np.sqrt(cov_D_def[2, 2] * cov_D_def[5, 5])),
        "Ag_admissible_std_min": Ag_stds_ex.min(axis=0).tolist(),
        "Ag_admissible_std_max": Ag_stds_ex.max(axis=0).tolist(),
        "Ag_admissible_corr_0.5_1.5_range": [float(Ag_corr_05_15.min()), float(Ag_corr_05_15.max())],
        "dipole_Dg_rho_scan": dipole_rho_scan,
        "models": corr_sens_models,
        "joint_nlo_etmc_conservative_corr_check": {
            "Dg_corr_used": [cD_cons[0], cD_cons[1], cD_cons[2]],
            "Ag_corr_used": [cA_cons[0], cA_cons[1], cA_cons[2]],
            "result": strip_private(joint_etmc_cons),
        },
        "joint_nlo_hackett_conservative_corr_check": {
            "Dg_corr_used": [cD_cons[0], cD_cons[1], cD_cons[2]],
            "Ag_corr_used": [cA_cons[0], cA_cons[1], cA_cons[2]],
            "result": strip_private(joint_hack_cons),
        },
    }

    # 6a3. Linearized Shared-Input Cross-Covariance Diagnostic (illustrating why Cov1+Cov2 is descriptive for shared-data pairs)
    print("\n[Stage 6a3] Computing linearized shared-input cross-covariance diagnostic for headline model pairs...")
    c_eff_sw = evolved_wilson_from_2gev(mu_f=1.5, mu0=2.0, mc=1.5, as_ref=0.303, nf=3, order="NLO")
    mask_gpd_sw = exp["xi"] > 0.45
    Sig_shared_sw = np.concatenate([err_h**2, [0.195**2, 0.1113**2, 0.008**2]])

    def _map_sandwich(model_key):
        m_s = models_out[model_key]
        pm_s = m_s["params"]; names_s = list(pm_s.keys())
        x0_s = np.array([pm_s[k]["map"] for k in names_s], dtype=float)
        mtype_s = m_s["model"]; pA_s, pC_s, th_s = m_s["pA"], m_s["pC"], m_s["th_err_dsig"]
        use_m_s = np.ones(len(mt_h), dtype=bool) if mtype_s.startswith("hQCD") else mask_gpd_sw
        sig2_s = err_h**2 + (th_s * y_h) ** 2
        idx_ng_s = names_s.index("n_gluex"); idx_nc_s = names_s.index("n_clas12")

        def _pred_sh(x):
            Ag0, mA, Cg0, mC = x[0], x[1], x[2], x[3]
            Ag_t = multipole_ff(mt_h, Ag0, mA, pA_s); Cg_t = multipole_ff(mt_h, Cg0, mC, pC_s)
            if mtype_s == "LO_GPD":
                pr = dsig_lo_gpd(eg_h, mt_h, Ag_t, Cg_t, alpha_s=0.3, conformal_factor=1.0)
            elif mtype_s == "NLO_GPD":
                Aq_t = multipole_ff(mt_h, 1.0 - Ag0, x[names_s.index("mAq")], pA_s)
                Cq_t = multipole_ff(mt_h, x[names_s.index("Cq0")], x[names_s.index("mCq")], pC_s)
                pr, _, _ = dsig_nlo_gpd(eg_h, mt_h, Ag_t, Cg_t, Aq_t, Cq_t, c_eff=c_eff_sw)
            elif mtype_s == "hQCD_fixed":
                pr = dsig_hqcd(eg_h, mt_h, Ag_t, Cg_t, Ag0, norm_ne=2.549, variant="mz22")
            else:
                pr = dsig_hqcd(eg_h, mt_h, Ag_t, Cg_t, Ag0, norm_ne=x[names_s.index("norm_ne")], variant="mz22")
            pr = pr * np.where(dsid_h == 0, x[idx_ng_s], x[idx_nc_s])
            return np.concatenate([pr, [x[idx_ng_s], x[idx_nc_s], Ag0]])

        obs_s = np.concatenate([y_h, [1.0, 1.0, 0.414]])
        W_s = np.concatenate([np.where(use_m_s, 1.0 / sig2_s, 0.0), [1.0 / 0.195**2, 1.0 / 0.1113**2, 1.0 / 0.008**2]])

        def _nlp_s(x):
            val = 0.5 * np.sum(W_s * (_pred_sh(x) - obs_s) ** 2)
            if mtype_s == "NLO_GPD":
                mAq, Cq0, mCq = x[names_s.index("mAq")], x[names_s.index("Cq0")], x[names_s.index("mCq")]
                val += 0.5 * (((mAq - 1.477) / (0.15 * 1.477)) ** 2 + ((Cq0 + 0.325) / 0.15) ** 2 + ((mCq - 0.99) / (0.25 * 0.99)) ** 2)
            return float(val)

        bnds_s = [(0.15, 0.75), (0.6, 4.0), (-3.5, 1.5), (0.45, 3.5)]
        if mtype_s == "NLO_GPD": bnds_s += [(0.5, 4.0), (-2.0, 1.0), (0.35, 3.5)]
        if mtype_s == "hQCD_marg": bnds_s += [(0.5, 8.0)]
        bnds_s += [(0.4, 1.8), (0.5, 1.6)]
        opt_s = minimize(_nlp_s, x0_s, method="L-BFGS-B", bounds=bnds_s, options={"ftol": 1e-13, "gtol": 1e-9})
        xm_s = opt_s.x; nd_s = len(xm_s)
        eps_s = 1e-4 * np.maximum(np.abs(xm_s), 0.1)
        H_s = np.zeros((nd_s, nd_s)); f0_s = _nlp_s(xm_s)
        for i in range(nd_s):
            ei = np.zeros(nd_s); ei[i] = eps_s[i]
            H_s[i, i] = (_nlp_s(xm_s + ei) - 2.0 * f0_s + _nlp_s(xm_s - ei)) / (eps_s[i] ** 2)
            for j in range(i + 1, nd_s):
                ej = np.zeros(nd_s); ej[j] = eps_s[j]
                H_s[i, j] = H_s[j, i] = (_nlp_s(xm_s + ei + ej) - _nlp_s(xm_s + ei - ej) - _nlp_s(xm_s - ei + ej) + _nlp_s(xm_s - ei - ej)) / (4.0 * eps_s[i] * eps_s[j])
        Hinv_s = np.linalg.inv(H_s)
        J_s = np.zeros((len(obs_s), nd_s))
        for i in range(nd_s):
            ei = np.zeros(nd_s); ei[i] = eps_s[i]
            J_s[:, i] = (_pred_sh(xm_s + ei) - _pred_sh(xm_s - ei)) / (2.0 * eps_s[i])
        def _gff_v(x):
            return np.concatenate([multipole_ff(T_GRID, x[0], x[1], pA_s), 4.0 * multipole_ff(T_GRID, x[2], x[3], pC_s)])
        G_s = np.zeros((2 * len(T_GRID), nd_s))
        for i in range(nd_s):
            ei = np.zeros(nd_s); ei[i] = eps_s[i]
            G_s[:, i] = (_gff_v(xm_s + ei) - _gff_v(xm_s - ei)) / (2.0 * eps_s[i])
        return Hinv_s, J_s, W_s, G_s

    shared_cov_diag = {}
    for k1_sw, k2_sw in (("LO_GPD_CT18_trip", "hQCD_fixed_CT18_trip"), ("NLO_GPD_CT18_th30", "hQCD_marg_CT18_diptrip")):
        H1i, J1, W1, G1 = _map_sandwich(k1_sw)
        H2i, J2, W2, G2 = _map_sandwich(k2_sw)
        C1 = G1 @ H1i @ G1.T; C2 = G2 @ H2i @ G2.T
        C12 = G1 @ (H1i @ (J1.T @ (np.diag(W1 * Sig_shared_sw * W2) @ J2)) @ H2i) @ G2.T
        rec_sw = {"t_grid": [float(v) for v in T_GRID], "Ag": {}, "Dg": {}}
        for lbl_sw, off_sw in (("Ag", 0), ("Dg", len(T_GRID))):
            rhos_sw, ratios_sw = [], []
            for idx_sw in range(len(T_GRID)):
                ii = off_sw + idx_sw
                s1_sw, s2_sw = np.sqrt(max(C1[ii, ii], 1e-18)), np.sqrt(max(C2[ii, ii], 1e-18))
                rho_sw = float(C12[ii, ii] / (s1_sw * s2_sw))
                sq_sw = float(np.hypot(s1_sw, s2_sw))
                sc_sw = float(np.sqrt(max(C1[ii, ii] + C2[ii, ii] - 2.0 * C12[ii, ii], 1e-18)))
                rhos_sw.append(rho_sw); ratios_sw.append(float(sc_sw / sq_sw))
            rec_sw[lbl_sw] = {"linearized_rho12": rhos_sw, "sigma_corr_over_sigma_quad": ratios_sw}
        shared_cov_diag[f"{k1_sw}__vs__{k2_sw}"] = rec_sw
        print(
            f"  {k1_sw} vs {k2_sw}: "
            f"Ag(0.5) rho={rec_sw['Ag']['linearized_rho12'][2]:+.3f} (sig_corr/sig_quad={rec_sw['Ag']['sigma_corr_over_sigma_quad'][2]:.2f}x), "
            f"Dg(0.5) rho={rec_sw['Dg']['linearized_rho12'][2]:+.3f} ({rec_sw['Dg']['sigma_corr_over_sigma_quad'][2]:.2f}x)"
        )
    results["shared_input_cross_covariance_diagnostic"] = shared_cov_diag

    # 6b. Correlated Total Cross-Section Consistency Check (28 verbatim GlueX+CLAS12 points from same event samples)
    print("\n[Stage 6b] Correlated total cross-section consistency check (28 verbatim points, same event samples) + GL quadrature convergence...")
    from models import t_limits
    tot_pts = []
    for ds_nm, id_ds in (("gluex_2023", 0), ("clas12_2026", 1)):
        for row in raw[ds_nm]["total"]:
            tot_pts.append((row["Eg"], row["sigma"], row["stat"], row["syst"], id_ds))
    eg_tot = np.array([r[0] for r in tot_pts], dtype=float)
    sig_tot = np.array([r[1] for r in tot_pts], dtype=float)
    err_tot = np.array([np.hypot(r[2], r[3]) for r in tot_pts], dtype=float)
    ds_tot = np.array([r[4] for r in tot_pts], dtype=int)
    mt_min_tot, mt_max_tot = t_limits(eg_tot)

    def _eval_tot_hqcd(p_map, pA_m, nq=64):
        x_gl, w_gl = np.polynomial.legendre.leggauss(nq)
        half = 0.5 * (mt_max_tot - mt_min_tot)
        mid = 0.5 * (mt_max_tot + mt_min_tot)
        mt_q = mid[:, None] + half[:, None] * x_gl[None, :]
        eg_q = np.broadcast_to(eg_tot[:, None], mt_q.shape)
        Ag0, mA, Cg0, mC = p_map["Ag0"]["map"], p_map["mA"]["map"], p_map["Cg0"]["map"], p_map["mC"]["map"]
        ne = p_map["norm_ne"]["map"] if "norm_ne" in p_map else 2.549
        dsig = dsig_hqcd(eg_q, mt_q, multipole_ff(mt_q, Ag0, mA, pA_m), multipole_ff(mt_q, Cg0, mC, 3), Ag0, norm_ne=ne, variant="mz22")
        return np.sum(dsig * (half[:, None] * w_gl[None, :]), axis=1)

    ref_gl = _eval_tot_hqcd(models_out["hQCD_marg_CT18_diptrip"]["params"], 2, nq=128)
    gl_conv = []
    for nq in (8, 16, 32, 64, 128):
        cur_gl = _eval_tot_hqcd(models_out["hQCD_marg_CT18_diptrip"]["params"], 2, nq=nq)
        gl_conv.append({"N_GL": nq, "max_rel_diff": float(np.max(np.abs(cur_gl - ref_gl) / ref_gl))})

    corr_total = {
        "n_points": int(len(eg_tot)),
        "same_event_samples_as_differential": True,
        "note": (
            "Correlated internal consistency check using the same GlueX (2023) and CLAS12 (2026) "
            "event samples as the differential fits, integrated over t and binned more finely in E_gamma "
            "(sharing events, acceptance/efficiency, photon flux/luminosity, and overall normalization). "
            "Not an independent out-of-sample test."
        ),
        "quadrature_convergence": gl_conv,
        "models": {},
    }
    for mk, pA_m in (("hQCD_fixed_CT18_trip", 3), ("hQCD_fixed_CT18_diptrip", 2), ("hQCD_marg_CT18_trip", 3), ("hQCD_marg_CT18_diptrip", 2), ("hQCD_marg_ETMC26", 2), ("Joint_hQCD_ETMC_HShape", 2)):
        pm = models_out[mk]["params"]
        sp_bare = _eval_tot_hqcd(pm, pA_m, nq=64)
        sp_norm = sp_bare * np.where(ds_tot == 0, pm["n_gluex"]["map"], pm["n_clas12"]["map"])
        corr_total["models"][mk] = {
            "chi2_per_pt_bare": float(np.sum(((sp_bare - sig_tot) / err_tot) ** 2) / len(eg_tot)),
            "chi2_per_pt_norm": float(np.sum(((sp_norm - sig_tot) / err_tot) ** 2) / len(eg_tot)),
        }
    # Also evaluate NLO GPD on the correlated near-threshold total cross-section subset where xi(E_gamma, t_min) >= 0.45
    xi_tmin = xi_lightfront(eg_tot, mt_min_tot)
    th_mask = xi_tmin >= 0.45
    c_eff_15 = evolved_wilson_from_2gev(mu_f=1.5, mu0=2.0, mc=1.5, as_ref=0.303, nf=3, order="NLO")
    x_gl, w_gl = np.polynomial.legendre.leggauss(64)
    half_th = 0.5 * (mt_max_tot[th_mask] - mt_min_tot[th_mask])
    mid_th = 0.5 * (mt_max_tot[th_mask] + mt_min_tot[th_mask])
    mt_q_th = mid_th[:, None] + half_th[:, None] * x_gl[None, :]
    eg_q_th = np.broadcast_to(eg_tot[th_mask, None], mt_q_th.shape)
    for mk in ("NLO_GPD_CT18_th30", "NLO_GPD_ETMC26_th30", "Joint_NLO_HackettFull", "Joint_NLO_ETMC_HShape"):
        pm = models_out[mk]["params"]
        Ag_q = multipole_ff(mt_q_th, pm["Ag0"]["map"], pm["mA"]["map"], 2)
        Cg_q = multipole_ff(mt_q_th, pm["Cg0"]["map"], pm["mC"]["map"], 3)
        Aq_q = multipole_ff(mt_q_th, 1.0 - pm["Ag0"]["map"], pm["mAq"]["map"], 2)
        Cq_q = multipole_ff(mt_q_th, pm["Cq0"]["map"], pm["mCq"]["map"], 3)
        dsig_q, _, _ = dsig_nlo_gpd(eg_q_th, mt_q_th, Ag_q, Cg_q, Aq_q, Cq_q, c_eff=c_eff_15)
        sp_bare = np.sum(dsig_q * (half_th[:, None] * w_gl[None, :]), axis=1)
        sp_norm = sp_bare * np.where(ds_tot[th_mask] == 0, pm["n_gluex"]["map"], pm["n_clas12"]["map"])
        corr_total["models"][mk + "_threshold_xi0.45"] = {
            "n_points": int(np.sum(th_mask)),
            "chi2_per_pt_bare": float(np.sum(((sp_bare - sig_tot[th_mask]) / err_tot[th_mask]) ** 2) / max(int(np.sum(th_mask)), 1)),
            "chi2_per_pt_norm": float(np.sum(((sp_norm - sig_tot[th_mask]) / err_tot[th_mask]) ** 2) / max(int(np.sum(th_mask)), 1)),
        }
    results["correlated_total_xsec_check"] = corr_total
    print("  GL quadrature N=32 max_rel_diff:", gl_conv[2]["max_rel_diff"], "| Correlated total-xsec models:", corr_total["models"])

    # 6c. NLO Quark-Gluon Destructive Interference Ratio + Unphysical Sign-Flip Barrier Profile Diagnostic
    q_int = {}
    for aname, (ag0_v, _) in ANCHORS.items():
        aq0_v = 1.0 - ag0_v
        q_int[aname] = {
            "Ag0": ag0_v, "Aq0": aq0_v,
            "cq_eff_Aq0": float(c_eff_15[0] * aq0_v),
            "cg_eff_Ag0": float(c_eff_15[1] * ag0_v),
            "destructive_ratio_t0": float(c_eff_15[0] * aq0_v / (c_eff_15[1] * ag0_v)),
            "net_H_t0_over_gluon_only": float(1.0 + c_eff_15[0] * aq0_v / (c_eff_15[1] * ag0_v)),
            "xsec_suppression_t0": float((1.0 + c_eff_15[0] * aq0_v / (c_eff_15[1] * ag0_v)) ** 2),
        }
    m_xi = exp["xi"] > 0.45
    mt_p, eg_p, y_p = exp["mt"][m_xi], exp["eg"][m_xi], exp["y"][m_xi]
    stat_p, syst_p, dsid_p = exp["stat"][m_xi], exp["syst"][m_xi], exp["dsid"][m_xi]
    clas_pt_p = np.sqrt(np.maximum(syst_p**2 - (0.1113 * y_p) ** 2, 0.0))
    err_p = np.where(dsid_p == 0, np.hypot(stat_p, syst_p), np.hypot(stat_p, clas_pt_p))
    sig2_p = err_p**2 + (0.30 * y_p) ** 2
    profile_mA = []
    for mA_fix in (0.70, 0.80, 0.90, 1.10, 1.30, 1.50, 1.80, 2.05, 2.30, 2.60):
        def _neg_lp_prof(x):
            Ag0, Cg0, mC, mAq, Cq0, mCq, ng, nc = x
            Ag_t = multipole_ff(mt_p, Ag0, mA_fix, 2); Cg_t = multipole_ff(mt_p, Cg0, mC, 3)
            Aq_t = multipole_ff(mt_p, 1.0 - Ag0, mAq, 2); Cq_t = multipole_ff(mt_p, Cq0, mCq, 3)
            pr, _, _ = dsig_nlo_gpd(eg_p, mt_p, Ag_t, Cg_t, Aq_t, Cq_t, c_eff=c_eff_15)
            pr = pr * np.where(dsid_p == 0, ng, nc)
            lp_v = -0.5 * np.sum(((pr - y_p) ** 2) / sig2_p)
            lp_v -= 0.5 * (((Ag0 - 0.414) / 0.008) ** 2 + ((mAq - 1.477) / (0.15 * 1.477)) ** 2
                           + ((Cq0 + 0.325) / 0.15) ** 2 + ((mCq - 0.99) / (0.25 * 0.99)) ** 2
                           + ((ng - 1.0) / 0.195) ** 2 + ((nc - 1.0) / 0.1113) ** 2)
            return float(-lp_v)
        rp = minimize(
            _neg_lp_prof, [0.414, -0.20, 1.4, 1.477, -0.325, 0.99, 1.0, 1.0],
            bounds=[(0.2, 0.7), (-3.5, 1.5), (0.45, 3.5), (0.5, 4.0), (-2.0, 1.0), (0.35, 3.5), (0.4, 1.8), (0.5, 1.6)],
        )
        Ag_t = multipole_ff(mt_p, rp.x[0], mA_fix, 2)
        Aq_t = multipole_ff(mt_p, 1.0 - rp.x[0], rp.x[3], 2)
        net_A = c_eff_15[1] * Ag_t + c_eff_15[0] * Aq_t
        profile_mA.append({
            "mA_GeV": mA_fix,
            "neg_log_post": float(rp.fun),
            "frac_pts_Heff_plus_Eeff_pos": float(np.mean(net_A > 0.0)),
            "Cg0_opt": float(rp.x[1]),
        })
    results["nlo_quark_gluon_interference"] = {"t0_ratios": q_int, "profile_mA_barrier_CT18_th30": profile_mA}
    print("  NLO quark/gluon interference ratios at t=0:", {k: round(v["destructive_ratio_t0"], 3) for k, v in q_int.items()})
    print("  Profile -logP(mA) barrier:", [(r["mA_GeV"], round(r["neg_log_post"], 2), round(r["frac_pts_Heff_plus_Eeff_pos"], 2)) for r in profile_mA])

    # 7. Exact 4-Way Systematic Uncertainty Budget at -t = 0.0, 0.5, 1.0, 1.5, 2.0 GeV^2
    print("\n[Stage 7] Computing 4-way uncertainty budget (Exp / Reaction / Extrap / Lattice-Continuum)...")
    budget = []
    # Baseline: NLO_GPD_CT18_th30
    base_g = models_out["NLO_GPD_CT18_th30"]["gff"]
    for idx_t in (0, 2, 4, 5, 6):
        tv = float(T_GRID[idx_t])
        # (1) Experimental stat+syst+norm (from NLO_GPD_CT18_th00 std)
        sig_exp_A = models_out["NLO_GPD_CT18_th00"]["gff"]["Ag_std"][idx_t]
        sig_exp_D = models_out["NLO_GPD_CT18_th00"]["gff"]["Dg_std"][idx_t]
        # (2a) Reaction-amplitude spread: half-range across {NLO_GPD_CT18_th30, hQCD_marg_CT18_diptrip, LO_GPD_CT18_diptrip}
        #      PLUS controlled NLO theory spread (scale mu_F in [1.06, 3.0], xi_min in [0.40, 0.55], cusp, th_err 0->60%)
        nlo_A = base_g["Ag_mean"][idx_t]
        hq_A = models_out["hQCD_marg_CT18_diptrip"]["gff"]["Ag_mean"][idx_t]
        lo_A = models_out["LO_GPD_CT18_diptrip"]["gff"]["Ag_mean"][idx_t]
        nlo_D = base_g["Dg_mean"][idx_t]
        hq_D = models_out["hQCD_marg_CT18_diptrip"]["gff"]["Dg_mean"][idx_t]
        lo_D = models_out["LO_GPD_CT18_diptrip"]["gff"]["Dg_mean"][idx_t]

        # Controlled NLO-internal reaction systematic (scale + xi + cusp + Bg + CFF-truncation error quadrature)
        dA_scale = 0.5 * (max(sens[k]["gff"]["Ag_mean"][idx_t] for k in ("muF_1.06","muF_1.27","muF_2.00","muF_3.00"))
                          - min(sens[k]["gff"]["Ag_mean"][idx_t] for k in ("muF_1.06","muF_1.27","muF_2.00","muF_3.00")))
        dD_scale = 0.5 * (max(sens[k]["gff"]["Dg_mean"][idx_t] for k in ("muF_1.06","muF_1.27","muF_2.00","muF_3.00"))
                          - min(sens[k]["gff"]["Dg_mean"][idx_t] for k in ("muF_1.06","muF_1.27","muF_2.00","muF_3.00")))
        dA_xi = 0.5 * (max(sens[k]["gff"]["Ag_mean"][idx_t] for k in ("xi_0.40","xi_0.45","xi_0.50","xi_0.55"))
                       - min(sens[k]["gff"]["Ag_mean"][idx_t] for k in ("xi_0.40","xi_0.45","xi_0.50","xi_0.55")))
        dD_xi = 0.5 * (max(sens[k]["gff"]["Dg_mean"][idx_t] for k in ("xi_0.40","xi_0.45","xi_0.50","xi_0.55"))
                       - min(sens[k]["gff"]["Dg_mean"][idx_t] for k in ("xi_0.40","xi_0.45","xi_0.50","xi_0.55")))
        dA_cusp = abs(sens["with_cusp"]["gff"]["Ag_mean"][idx_t] - nlo_A)
        dD_cusp = abs(sens["with_cusp"]["gff"]["Dg_mean"][idx_t] - nlo_D)
        dA_model_nlo_vs_hq = abs(nlo_A - hq_A)
        dD_model_nlo_vs_hq = abs(nlo_D - hq_D)
        dA_model_lo_vs_nlo = abs(lo_A - nlo_A)
        dD_model_lo_vs_nlo = abs(lo_D - nlo_D)

        # (3) Extrapolation spread: Dipole-Tripole vs Tripole-Tripole vs z-exp (k_max=4) under NLO GPD
        A_ext = [nlo_A, models_out["NLO_GPD_CT18_trip"]["gff"]["Ag_mean"][idx_t], zexp_conv["NLO_GPD_CT18"][2]["gff"]["Ag_mean"][idx_t]]
        D_ext = [nlo_D, models_out["NLO_GPD_CT18_trip"]["gff"]["Dg_mean"][idx_t], zexp_conv["NLO_GPD_CT18"][2]["gff"]["Dg_mean"][idx_t]]
        sig_extrap_A = 0.5 * (max(A_ext) - min(A_ext))
        sig_extrap_D = 0.5 * (max(D_ext) - min(D_ext))

        # (4) Lattice systematic: Hackett single-ensemble vs ETMC 2026 continuum shift + Hackett finite-t error
        lat_shift_A = abs(lat_summary_z["Ag_mean"][idx_t] - lat_summary_etmc_rescaled["Ag_mean"][idx_t])
        lat_stat_A = lat_summary_z["Ag_std"][idx_t]
        lat_extrap_D = abs(lat_summary_dp["Dg_mean"][idx_t] - lat_summary_z["Dg_mean"][idx_t])
        lat_stat_D = lat_summary_z["Dg_std"][idx_t]
        # Shift in NLO GPD extraction when switching anchor from Hackett24 -> ETMC26
        anchor_shift_A = abs(models_out["NLO_GPD_Hackett24_th30"]["gff"]["Ag_mean"][idx_t] - models_out["NLO_GPD_ETMC26_th30"]["gff"]["Ag_mean"][idx_t])
        anchor_shift_D = abs(models_out["NLO_GPD_Hackett24_th30"]["gff"]["Dg_mean"][idx_t] - models_out["NLO_GPD_ETMC26_th30"]["gff"]["Dg_mean"][idx_t])

        budget.append({
            "mt_GeV2": tv,
            "Ag_NLO_CT18": nlo_A, "Ag_hQCD_marg_CT18": hq_A, "Ag_Hackett_zexp": lat_summary_z["Ag_mean"][idx_t], "Ag_ETMC26_rescaled": lat_summary_etmc_rescaled["Ag_mean"][idx_t],
            "Dg_NLO_CT18": nlo_D, "Dg_hQCD_marg_CT18": hq_D, "Dg_Hackett_zexp": lat_summary_z["Dg_mean"][idx_t], "Dg_Hackett_dipole": lat_summary_dp["Dg_mean"][idx_t],
            "Ag_budget": {
                "exp_stat_syst_norm": sig_exp_A,
                "nlo_scale": dA_scale, "nlo_xi_cut": dA_xi, "open_charm_cusp": dA_cusp,
                "reaction_NLO_vs_hQCD": dA_model_nlo_vs_hq, "reaction_LO_vs_NLO": dA_model_lo_vs_nlo,
                "extrap_multipole_vs_zexp": sig_extrap_A,
                "lattice_single_to_cont_shift": lat_shift_A, "lattice_hackett_stat": lat_stat_A,
                "exp_anchor_Hackett_to_ETMC": anchor_shift_A,
            },
            "Dg_budget": {
                "exp_stat_syst_norm": sig_exp_D,
                "nlo_scale": dD_scale, "nlo_xi_cut": dD_xi, "open_charm_cusp": dD_cusp,
                "reaction_NLO_vs_hQCD": dD_model_nlo_vs_hq, "reaction_LO_vs_NLO": dD_model_lo_vs_nlo,
                "extrap_multipole_vs_zexp": sig_extrap_D,
                "lattice_dipole_vs_zexp": lat_extrap_D, "lattice_hackett_stat": lat_stat_D,
                "exp_anchor_Hackett_to_ETMC": anchor_shift_D,
            },
        })
        print(
            f"  -t={tv:4.2f}: Ag [exp={sig_exp_A:.3f}, NLO-hQ={dA_model_nlo_vs_hq:.3f}, extrap={sig_extrap_A:.3f}, lat_cont={lat_shift_A:.3f}] | "
            f"Dg [exp={sig_exp_D:.3f}, NLO-hQ={dD_model_nlo_vs_hq:.3f}, extrap={sig_extrap_D:.3f}, lat_stat={lat_stat_D:.3f}]"
        )

    results["models"] = strip_private(models_out)
    results["sensitivity"] = strip_private(sens)
    results["zexp_convergence"] = strip_private(zexp_conv)
    results["mcmc_convergence"] = mcmc_conv
    results["tensions"] = tensions
    results["uncertainty_budget"] = budget
    results["wall_time_sec"] = float(time.time() - t0_wall)

    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone in {results['wall_time_sec']:.1f} s. Saved {OUT_PATH}")


if __name__ == "__main__":
    main()
