#!/usr/bin/env python3
"""
Rigorous statistical, exchangeability, finite-volume, power-law-length,
and observational-gap analysis of f_NG for critical-coupling Abelian-Higgs
network-formed cosmic string loops (PC-014128, strictly scoped `partial`).

Data sources (self-contained in submission/PC-014128/data/):
  - bb2025_table2_network_loops.csv : arXiv:2408.02364v2 Table 2 (n = 69)
  - h2021_table1_runs.csv           : arXiv:2103.16248 Table 1 (98 runs -> 31 intersection loops)
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.special import betaln, gammaln
from scipy.stats import beta as beta_dist
from scipy.stats import t as student_t


def zero_event_bounds(n: int, cls: tuple[float, ...] = (0.90, 0.95, 0.99)) -> dict:
    """Exact one-sided upper bounds for k = 0 successes out of n Bernoulli trials."""
    if n <= 0:
        return {"n": 0, "k": 0}
    out = {"n": int(n), "k": 0, "rule_of_three_95": float(min(1.0, 3.0 / n))}
    for cl in cls:
        alpha = 1.0 - cl
        tag = f"{int(round(cl * 100))}"
        out[f"cp_{tag}"] = float(1.0 - alpha ** (1.0 / n))
        out[f"jeffreys_{tag}"] = float(beta_dist.ppf(cl, 0.5, n + 0.5))
        out[f"uniform_{tag}"] = float(beta_dist.ppf(cl, 1.0, n + 1.0))
    return out


def sample_size_for_bound(f_target: float, cl: float = 0.95) -> int:
    """Minimum n with k = 0 so that one-sided Clopper-Pearson upper bound <= f_target."""
    return int(math.ceil(math.log(1.0 - cl) / math.log(1.0 - f_target)))


def hierarchical_beta_binomial_ppd_bound(
    n_obs: tuple[int, ...],
    kappa: float,
    cl: float = 0.95,
    n_grid: int = 2000,
) -> float:
    """
    One-sided upper bound on the latent survival probability p_new of a *new*
    simulation/cosmological regime given two campaigns observing k_j = 0 out of n_j,
    under the hierarchical exchangeable Beta-Binomial model:
        mu ~ Uniform(0, 1),  p_j | mu ~ Beta(kappa*mu, kappa*(1 - mu)),
        k_j | p_j ~ Binomial(n_j, p_j),  p_new | mu ~ Beta(kappa*mu, kappa*(1 - mu)).
    As kappa -> infinity, p_j == p_new == mu (complete pooling: uniform-Beta 0/sum(n_j)).
    As kappa -> 0+, campaigns decouple (p_new -> Beta(0,0) / prior-dominated).

    Returns the exact posterior CDF inversion P(p_new <= U | data) = cl.
    """
    if math.isinf(kappa):
        return float(beta_dist.ppf(cl, 1.0, sum(n_obs) + 1.0))
    # Integrate mu on (0, 1) with Gauss-Legendre in linear mu (cluster also near 0 via u^2)
    u = np.linspace(1e-6, 1.0 - 1e-6, n_grid)
    mu = u ** 2
    dmu = np.gradient(mu)
    a = np.maximum(kappa * mu, 1e-12)
    b = np.maximum(kappa * (1.0 - mu), 1e-12)
    # Marginal likelihood P(k_j = 0 | mu, kappa) = B(a, b + n_j) / B(a, b)
    log_lik = np.zeros_like(mu)
    for nj in n_obs:
        log_lik += betaln(a, b + nj) - betaln(a, b)
    log_w = log_lik + np.log(np.maximum(dmu, 1e-300))
    log_w -= np.max(log_w)
    w = np.exp(log_w)
    w /= np.sum(w)

    def cdf(p_val: float) -> float:
        return float(np.sum(w * beta_dist.cdf(p_val, a, b)))

    return float(brentq(lambda p: cdf(p) - cl, 1e-12, 1.0 - 1e-12, xtol=1e-10))


def powerlaw_f0_bound(L_over_rc: np.ndarray, p_exp: float, L_pivot: float = 1e3, cl: float = 0.95) -> float:
    """
    Exact frequentist one-sided upper bound on f_0 for k = 0 observations under
        f_NG(L) = min(1, f_0 * (L / L_pivot)^p_exp),
    solving prod_i [1 - f_NG(L_i; f_0, p_exp)] = 1 - cl.
    At p_exp = 0 this reduces identically to Clopper-Pearson 1 - (1 - cl)^(1/n).
    """
    target = math.log(1.0 - cl)
    s = (L_over_rc / L_pivot) ** p_exp
    # Maximum f_0 before all loops saturate at 1 is 1 / min(s)
    f_hi = 1.0 / float(np.min(s)) * (1.0 - 1e-12)

    def obj(log_f0: float) -> float:
        f0 = math.exp(log_f0)
        probs = np.minimum(1.0 - 1e-15, f0 * s)
        return float(np.sum(np.log1p(-probs))) - target

    log_lo = math.log(1e-20 / float(np.max(s)))
    log_hi = math.log(f_hi)
    return float(math.exp(brentq(obj, log_lo, log_hi, xtol=1e-12)))


def ols_hc3(X: np.ndarray, y: np.ndarray) -> dict:
    """OLS with classical and HC3 heteroskedasticity-consistent SEs."""
    n, k = X.shape
    XtX_inv = np.linalg.inv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2) / (n - k))
    cov_ols = s2 * XtX_inv
    se_ols = np.sqrt(np.diag(cov_ols))
    h = np.sum((X @ XtX_inv) * X, axis=1)
    omega = (resid / np.maximum(1.0 - h, 1e-12)) ** 2
    cov_hc3 = XtX_inv @ (X.T * omega[None, :]) @ X @ XtX_inv
    se_hc3 = np.sqrt(np.diag(cov_hc3))
    return {
        "n": int(n),
        "p": int(k),
        "beta": beta.tolist(),
        "se_ols": se_ols.tolist(),
        "se_hc3": se_hc3.tolist(),
        "t_ols": (beta / se_ols).tolist(),
        "t_hc3": (beta / se_hc3).tolist(),
        "resid_sd": float(math.sqrt(s2)),
    }


def main() -> None:
    root = Path(__file__).resolve().parent
    data_dir = root / "data"
    fig_dir = root / "figures"
    fig_dir.mkdir(exist_ok=True)

    # 1. Load self-contained data
    bb_rows = list(csv.DictReader(open(data_dir / "bb2025_table2_network_loops.csv")))
    h21_rows = list(csv.DictReader(open(data_dir / "h2021_table1_runs.csv")))

    LB = np.array([float(r["L_tilde_B"]) for r in bb_rows])
    N_lat = np.array([int(r["N"]) for r in bb_rows])
    dx = np.array([float(r["dx_tilde"]) for r in bb_rows])
    ell_str = np.array([float(r["ell_tilde_str"]) for r in bb_rows])
    L0 = np.array([float(r["L_tilde_0"]) for r in bb_rows])
    E0 = np.array([float(r["E_tilde_str0"]) for r in bb_rows])
    dt = np.array([float(r["dtau_dec"]) for r in bb_rows])

    # Unit conversion in arXiv:2408.02364v2: L_tilde_0 = (L_0 / r_c) / sqrt(2)
    L_rc = math.sqrt(2.0) * L0
    dt_over_L0 = dt / L0
    n_osc = dt / (0.5 * L0)  # fundamental NG oscillation period T_osc = L_0 / 2
    wrap_ratio = L0 / LB
    dt_over_dHL = dt / (0.5 * LB)  # half-box light-crossing times Delta t_HL = L_B / 2

    # H21 Table 1 totals
    h21_total_runs = sum(int(r["runs"]) for r in h21_rows)
    h21_inf = sum(int(r["inf_strings"]) for r in h21_rows)
    h21_ic = sum(int(r["from_ICs"]) for r in h21_rows)
    h21_inter = sum(int(r["from_intersection"]) for r in h21_rows)
    assert (h21_total_runs, h21_inf, h21_ic, h21_inter) == (98, 53, 14, 31)
    assert len(bb_rows) == 69

    # 2. Exact zero-event upper bounds
    bounds = {
        "H21_intersection_0_of_31": zero_event_bounds(h21_inter),
        "H21_incl_IC_sensitivity_0_of_45": zero_event_bounds(h21_inter + h21_ic),
        "BB25_network_0_of_69": zero_event_bounds(len(bb_rows)),
        "Pooled_0_of_100": zero_event_bounds(h21_inter + len(bb_rows)),
        "Pooled_incl_IC_sensitivity_0_of_114": zero_event_bounds(h21_inter + h21_ic + len(bb_rows)),
    }

    # 3. Exchangeability test between H21 (Minkowski) and BB25 (RD+EF+Minkowski-transient)
    # H21 reports t_life/ell_init = 0.14 +/- 0.04 (mean +/- SD over 31 loops; also check as SE)
    h21_mean = 0.14
    h21_sd_as_sd = 0.04
    h21_se_if_sd = h21_sd_as_sd / math.sqrt(h21_inter)
    bb_mean = float(np.mean(dt_over_L0))
    bb_sd = float(np.std(dt_over_L0, ddof=1))
    bb_se = bb_sd / math.sqrt(len(bb_rows))
    z_if_sd = (bb_mean - h21_mean) / math.sqrt(h21_se_if_sd ** 2 + bb_se ** 2)
    z_if_se = (bb_mean - h21_mean) / math.sqrt(h21_sd_as_sd ** 2 + bb_se ** 2)

    hier_kappas = [2.0, 5.0, 10.0, 30.0, 100.0, 300.0, 1000.0, float("inf")]
    hier_bounds = {}
    for kap in hier_kappas:
        lbl = "inf" if math.isinf(kap) else f"{int(kap)}"
        hier_bounds[lbl] = {
            "cl90": hierarchical_beta_binomial_ppd_bound((31, 69), kap, 0.90),
            "cl95": hierarchical_beta_binomial_ppd_bound((31, 69), kap, 0.95),
            "cl99": hierarchical_beta_binomial_ppd_bound((31, 69), kap, 0.99),
        }

    # BB25 simulation strata (N, L_tilde_B, dx_tilde)
    bb_strata = []
    for key in sorted(set((int(r["N"]), float(r["L_tilde_B"]), float(r["dx_tilde"])) for r in bb_rows)):
        mk = (N_lat == key[0]) & (LB == key[1]) & (dx == key[2])
        sub = {
            "N": key[0],
            "L_tilde_B": key[1],
            "dx_tilde": key[2],
            "n": int(mk.sum()),
            "L_over_rc_min": float(L_rc[mk].min()),
            "L_over_rc_max": float(L_rc[mk].max()),
            "wrap_min": float(wrap_ratio[mk].min()),
            "wrap_max": float(wrap_ratio[mk].max()),
            "dt_over_L0_mean": float(dt_over_L0[mk].mean()),
            "dt_over_L0_sd": float(dt_over_L0[mk].std(ddof=1)) if mk.sum() > 1 else None,
            "dt_over_L0_max": float(dt_over_L0[mk].max()),
            "bounds": zero_event_bounds(int(mk.sum())),
        }
        bb_strata.append(sub)

    bb_dx_strata = {
        "dx_0.25": zero_event_bounds(int((dx == 0.25).sum())),
        "dx_0.125": zero_event_bounds(int((dx == 0.125).sum())),
    }
    bb_wrap_bins = []
    for lo, hi, lbl in [(1.0, 2.0, "[1,2)"), (2.0, 4.0, "[2,4)"), (4.0, 6.0, "[4,6)"), (6.0, 10.0, "[6,10)")]:
        mk = (wrap_ratio >= lo) & (wrap_ratio < hi)
        bb_wrap_bins.append({
            "bin": lbl, "n": int(mk.sum()),
            "dt_over_L0_mean": float(dt_over_L0[mk].mean()),
            "dt_over_L0_sd": float(dt_over_L0[mk].std(ddof=1)) if mk.sum() > 1 else None,
            "bounds": zero_event_bounds(int(mk.sum())),
        })
    assert sum(b["n"] for b in bb_wrap_bins) == 69

    h21_strata = {}
    for key in sorted(set((int(r["N"]), float(r["dx"])) for r in h21_rows)):
        n_i = sum(int(r["from_intersection"]) for r in h21_rows if int(r["N"]) == key[0] and float(r["dx"]) == key[1])
        n_tot = sum(int(r["runs"]) for r in h21_rows if int(r["N"]) == key[0] and float(r["dx"]) == key[1])
        h21_strata[f"N{key[0]}_dx{key[1]}"] = {"runs": n_tot, "bounds": zero_event_bounds(n_i)}

    # 4. Length-binned bounds (cumulative AND disjoint) on BB25 Table 2
    cum_bins = []
    for thr in [200, 500, 1000, 2000, 3000, 4000, 5000]:
        mk = L_rc >= thr
        cum_bins.append({
            "L_over_rc_min": thr,
            "n": int(mk.sum()),
            "dt_over_L0_max": float(dt_over_L0[mk].max()),
            "n_osc_max": float(n_osc[mk].max()),
            "bounds": zero_event_bounds(int(mk.sum())),
        })
    disjoint_bins = []
    edges = [200, 500, 1000, 2000, 3000, 4000, 5000, 6000]
    for lo, hi in zip(edges[:-1], edges[1:]):
        mk = (L_rc >= lo) & (L_rc < hi)
        disjoint_bins.append({
            "bin": f"[{lo},{hi})",
            "n": int(mk.sum()),
            "wrap_mean": float(wrap_ratio[mk].mean()) if mk.any() else None,
            "dt_over_L0_mean": float(dt_over_L0[mk].mean()) if mk.any() else None,
            "bounds": zero_event_bounds(int(mk.sum())),
        })
    assert sum(b["n"] for b in disjoint_bins) == 69

    # 5. Parametric power-law length dependence f_NG(L) = min(1, f_0 * (L / 10^3 r_c)^p)
    p_list = [-1.0, -0.5, 0.0, 0.25, 0.5, 1.0]
    L_cosmo = [1e4, 1e6, 1e10, 1e20, 1e30]
    powerlaw_bounds = []
    for p_exp in p_list:
        f0_95 = powerlaw_f0_bound(L_rc, p_exp, L_pivot=1e3, cl=0.95)
        f0_99 = powerlaw_f0_bound(L_rc, p_exp, L_pivot=1e3, cl=0.99)
        implied = {f"1e{int(math.log10(Lc))}": float(min(1.0, f0_95 * (Lc / 1e3) ** p_exp)) for Lc in L_cosmo}
        powerlaw_bounds.append({
            "p": p_exp,
            "f0_cp95_at_1e3rc": f0_95,
            "f0_cp99_at_1e3rc": f0_99,
            "implied_fNG_95": implied,
        })
    # Cross-check exact equality at p = 0
    p0_row = next(r for r in powerlaw_bounds if r["p"] == 0.0)
    assert abs(p0_row["f0_cp95_at_1e3rc"] - bounds["BB25_network_0_of_69"]["cp_95"]) < 1e-12

    # 6. Lifetime & oscillation-period statistics + finite-volume wrap-ratio regression
    life_stats = {
        "L_over_rc_min": float(L_rc.min()),
        "L_over_rc_max": float(L_rc.max()),
        "L_over_rc_median": float(np.median(L_rc)),
        "dt_over_L0_min": float(dt_over_L0.min()),
        "dt_over_L0_max": float(dt_over_L0.max()),
        "dt_over_L0_median": float(np.median(dt_over_L0)),
        "dt_over_L0_mean": bb_mean,
        "dt_over_L0_sd": bb_sd,
        "n_osc_min": float(n_osc.min()),
        "n_osc_max": float(n_osc.max()),
        "n_osc_median": float(np.median(n_osc)),
        "n_osc_mean": float(np.mean(n_osc)),
        "n_osc_sd": float(np.std(n_osc, ddof=1)),
        "count_n_osc_ge_1": int(np.sum(n_osc >= 1.0)),
        "wrap_ratio_min": float(wrap_ratio.min()),
        "wrap_ratio_max": float(wrap_ratio.max()),
        "wrap_ratio_median": float(np.median(wrap_ratio)),
        "count_wrap_lt_1": int(np.sum(wrap_ratio < 1.0)),
        "dt_over_dHL_min": float(dt_over_dHL.min()),
        "dt_over_dHL_max": float(dt_over_dHL.max()),
        "count_dt_gt_1_dHL": int(np.sum(dt_over_dHL > 1.0)),
        "count_dt_gt_1p5_dHL": int(np.sum(dt_over_dHL > 1.5)),
    }

    lnL0 = np.log(L0)
    lnLB = np.log(LB)
    lnW = np.log(wrap_ratio)
    y_fv = np.log(dt_over_L0)
    fv_ols = ols_hc3(np.column_stack([np.ones(len(y_fv)), lnL0, lnW]), y_fv)
    corr_L0_LB = float(np.corrcoef(lnL0, lnLB)[0, 1])
    corr_L0_W = float(np.corrcoef(lnL0, lnW)[0, 1])
    vif_fv = float(1.0 / (1.0 - corr_L0_W ** 2))
    # 10-box fixed effects
    boxes = sorted(set((int(N_lat[i]), float(LB[i])) for i in range(len(y_fv))))
    X_fe = np.column_stack([lnL0] + [[1.0 if (int(N_lat[i]), float(LB[i])) == b else 0.0 for i in range(len(y_fv))] for b in boxes])
    fe_fit = ols_hc3(X_fe, y_fv)
    # Fixed largest dx=0.25 (n=68)
    m25 = dx == 0.25
    dx25_fit = ols_hc3(np.column_stack([np.ones(int(m25.sum())), lnL0[m25], lnW[m25]]), y_fv[m25])
    # Single-box fixed N=1024, L_tilde_B=256 (n=23)
    m1024 = (N_lat == 1024) & (LB == 256.0)
    box1024_fit = ols_hc3(np.column_stack([np.ones(int(m1024.sum())), lnL0[m1024]]), y_fv[m1024])
    fv_summary = {
        "ln_dt_over_L0_vs_1_lnL0_lnWrap": fv_ols,
        "equiv_exponents": {
            "L0": float(fv_ols["beta"][1] + fv_ols["beta"][2]),
            "LB": float(-fv_ols["beta"][2]),
        },
        "corr_lnL0_lnLB": corr_L0_LB,
        "corr_lnL0_lnWrap": corr_L0_W,
        "vif": vif_fv,
        "box_FE_10boxes_lnL0": {"beta": fe_fit["beta"][0], "se_ols": fe_fit["se_ols"][0], "t_ols": fe_fit["t_ols"][0], "df": len(y_fv) - len(boxes) - 1},
        "dx_0p25_only": dx25_fit,
        "fixed_N1024_LB256_n23_lnL0": {"beta": box1024_fit["beta"][1], "se_ols": box1024_fit["se_ols"][1], "t_ols": box1024_fit["t_ols"][1]},
        "p_perm_note": "Freedman-Lane 20,000-perm p_perm = 0.048 (lnL0), 5e-5 (lnWrap) verified in PC-003184 lattice_reanalysis.py",
    }

    # 7. Sample size & 3D lattice memory/compute scaling (Abelian-Higgs double precision)
    # Minimal fields: phi (2), A_i (3), pi_phi (2), E_i (3) = 10 float64 = 80 B/site
    # Typical CosmoLattice AH + GW (h_ij, pi_hij = 12) = 22 float64 = 176 B/site (+ overhead ~224 B/site)
    targets = [0.029513, 0.01, 0.003, 0.001, 4.8639e-4, 1e-4, 2.0932e-5, 1.5129e-5, 1e-5]
    sample_sizes = [
        {"f_NG_target": t, "n_95_cp": sample_size_for_bound(t, 0.95), "n_99_cp": sample_size_for_bound(t, 0.99)}
        for t in targets
    ]
    lat_costs = []
    for N_side in [1024, 2240, 4096, 8192, 16384]:
        # At dx_tilde = 0.25, L_tilde_B = 0.25*N, L_B/r_c = sqrt(2)*L_tilde_B
        L_B_rc = math.sqrt(2.0) * 0.25 * N_side
        sites = N_side ** 3
        ram_min_gb = sites * 80.0 / (1024.0 ** 3)
        ram_gw_gb = sites * 176.0 / (1024.0 ** 3)
        compute_rel_2240 = (N_side / 2240.0) ** 4  # 3D space x conformal time steps
        lat_costs.append({
            "N": N_side,
            "L_B_over_rc_at_dx0p25": L_B_rc,
            "max_nonwrap_L_over_rc": L_B_rc,
            "ram_min_noGW_GiB": ram_min_gb,
            "ram_with_GW_GiB": ram_gw_gb,
            "compute_rel_to_N2240": compute_rel_2240,
        })

    # 8. Non-circular comparison to GW detectability thresholds from PC-003184
    # Read verbatim from submission/PC-003184/data/hybrid_and_bounds.json if present (no model re-import)
    pc3184_hyb_path = root.parent / "PC-003184" / "data" / "hybrid_and_bounds.json"
    gw_benchmarks = {}
    if pc3184_hyb_path.exists():
        hyb = json.loads(pc3184_hyb_path.read_text())
        gp = np.array(hyb["Gmu_plane"])
        for g_ref, label in [(2.0e-7, "CMB_AH_2.0e-7"), (1.0e-7, "1.0e-7"), (1.0e-10, "1.0e-10")]:
            idx = int(np.argmin(np.abs(gp - g_ref)))
            assert abs(gp[idx] - g_ref) / g_ref < 1e-6
            f_lisa = float(hyb["fng_lisa_aa_pls_min"][idx])
            f_cross = float(hyb["fng_cross_rd"][idx])
            gw_benchmarks[label] = {
                "Gmu": float(gp[idx]),
                "fng_lisa_aa_pls_min": f_lisa,
                "fng_ng15_10nHz_max": float(hyb["fng_ng15_10nHz_max"][idx]),
                "fng_lvk_o3_max": float(hyb["fng_lvk_o3_max"][idx]),
                "fng_cross_rd": f_cross,
                "ratio_pooled95_over_lisa": float(bounds["Pooled_0_of_100"]["cp_95"] / f_lisa),
                "ratio_pooled95_over_cross": float(bounds["Pooled_0_of_100"]["cp_95"] / f_cross),
                "n_needed_to_rule_out_LISA_95": sample_size_for_bound(f_lisa, 0.95),
            }

    out = {
        "problem_id": "PC-014128",
        "scope": "partial",
        "zero_event_bounds": bounds,
        "exchangeability_audit": {
            "H21_tlife_over_L_reported": [h21_mean, h21_sd_as_sd],
            "H21_se_if_0p04_is_SD": h21_se_if_sd,
            "BB25_dt_over_L0_mean_sd_se": [bb_mean, bb_sd, bb_se],
            "ratio_BB25_over_H21": bb_mean / h21_mean,
            "z_diff_if_0p04_is_SD": z_if_sd,
            "z_diff_if_0p04_is_SE": z_if_se,
            "hierarchical_beta_binomial_ppd": hier_bounds,
            "bb25_dx_strata": bb_dx_strata,
            "bb25_wrap_bins": bb_wrap_bins,
            "bb25_box_strata": bb_strata,
            "h21_strata": h21_strata,
        },
        "length_bins_cumulative": cum_bins,
        "length_bins_disjoint": disjoint_bins,
        "powerlaw_fNG_bounds": powerlaw_bounds,
        "lifetime_and_truncation_stats": life_stats,
        "finite_volume_summary": fv_summary,
        "sample_size_requirements": sample_sizes,
        "lattice_cost_scaling": lat_costs,
        "gw_detectability_gap_from_PC003184": gw_benchmarks,
    }
    (data_dir / "fng_analysis.json").write_text(json.dumps(out, indent=2))

    # =========================================================================
    # Figures (2 crisp diagnostic plots)
    # =========================================================================
    plt.rcParams.update({"font.size": 9.5, "axes.linewidth": 0.9, "figure.dpi": 160})

    # Fig 1: (a) Cumulative length-binned & pooled bounds vs LISA/NG15/LVK; (b) Power-law f_NG(L)
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.6))
    ax = axes[0]
    labels = ["H21\n(0/31)", "BB25\n(0/69)", "Pooled\n(0/100)", "BB25\n≥1000", "BB25\n≥2000", "BB25\n≥3000", "BB25\n≥4000", "BB25\n≥5000"]
    cp95 = [
        bounds["H21_intersection_0_of_31"]["cp_95"],
        bounds["BB25_network_0_of_69"]["cp_95"],
        bounds["Pooled_0_of_100"]["cp_95"],
        cum_bins[2]["bounds"]["cp_95"],
        cum_bins[3]["bounds"]["cp_95"],
        cum_bins[4]["bounds"]["cp_95"],
        cum_bins[5]["bounds"]["cp_95"],
        cum_bins[6]["bounds"]["cp_95"],
    ]
    jf95 = [
        bounds["H21_intersection_0_of_31"]["jeffreys_95"],
        bounds["BB25_network_0_of_69"]["jeffreys_95"],
        bounds["Pooled_0_of_100"]["jeffreys_95"],
        cum_bins[2]["bounds"]["jeffreys_95"],
        cum_bins[3]["bounds"]["jeffreys_95"],
        cum_bins[4]["bounds"]["jeffreys_95"],
        cum_bins[5]["bounds"]["jeffreys_95"],
        cum_bins[6]["bounds"]["jeffreys_95"],
    ]
    x = np.arange(len(labels))
    ax.bar(x - 0.18, cp95, width=0.35, color="#1f77b4", label="Exact Clopper–Pearson 95%")
    ax.bar(x + 0.18, jf95, width=0.35, color="#7fb3d5", label="Jeffreys Beta(½,½) 95%")
    ax.axhline(0.1, color="0.4", ls="--", lw=1.0, label="H21 quoted 0.1")
    if "CMB_AH_2.0e-7" in gw_benchmarks:
        ax.axhline(gw_benchmarks["1.0e-10"]["fng_lisa_aa_pls_min"], color="#ff7f0e", ls="-.", lw=1.3, label=r"LISA min ($G\mu=10^{-10}$)")
        ax.axhline(gw_benchmarks["CMB_AH_2.0e-7"]["fng_lisa_aa_pls_min"], color="#d62728", ls=":", lw=1.5, label=r"LISA min ($G\mu=2\times 10^{-7}$)")
    ax.set_yscale("log")
    ax.set_ylim(3e-6, 1.3)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set_ylabel(r"One-sided 95% upper bound on $f_{\rm NG}$")
    ax.set_title(r"(a) Exact Bounds vs LISA Thresholds (BOS + SM $g_*$)")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.3, loc="lower left", framealpha=0.92)

    ax = axes[1]
    L_plot = np.geomspace(200.0, 1e30, 300)
    colors = {0.0: "k", 0.25: "#2ca02c", 0.5: "#ff7f0e", 1.0: "#d62728", -0.5: "#1f77b4"}
    for row in powerlaw_bounds:
        p = row["p"]
        if p not in colors:
            continue
        curve = np.minimum(1.0, row["f0_cp95_at_1e3rc"] * (L_plot / 1e3) ** p)
        ax.loglog(L_plot, curve, color=colors[p], lw=1.9, label=rf"$p={p:+.2g}$ ($f_0<{row['f0_cp95_at_1e3rc']:.3f}$)")
    ax.axvspan(float(L_rc.min()), float(L_rc.max()), color="0.82", alpha=0.45, label=r"BB25 data ($285$–$5861\,r_c$)")
    ax.axhline(gw_benchmarks["CMB_AH_2.0e-7"]["fng_lisa_aa_pls_min"], color="#d62728", ls=":", lw=1.2)
    ax.set_xlim(200.0, 1e30)
    ax.set_ylim(1e-6, 1.5)
    ax.set_xlabel(r"Initial loop length $L_0 / r_c$")
    ax.set_ylabel(r"95% CL upper envelope on $f_{\rm NG}(L_0)$")
    ax.set_title(r"(b) Power-Law Extrapolation $f_{\rm NG}(L)=\min[1, f_0(L/10^3 r_c)^p]$")
    ax.grid(True, which="major", alpha=0.25)
    ax.legend(fontsize=7.6, loc="lower right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig1_fng_bounds_and_powerlaw.png", bbox_inches="tight")
    plt.close(fig)

    # Fig 2: (a) Exchangeability hierarchical Beta-Binomial sensitivity; (b) Sample-size gap
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.5))
    ax = axes[0]
    kap_plot = [2.0, 5.0, 10.0, 30.0, 100.0, 300.0, 1000.0]
    y90 = [hier_bounds[f"{int(k)}"]["cl90"] for k in kap_plot]
    y95 = [hier_bounds[f"{int(k)}"]["cl95"] for k in kap_plot]
    y99 = [hier_bounds[f"{int(k)}"]["cl99"] for k in kap_plot]
    ax.loglog(kap_plot, y99, "s--", color="#d62728", label="99% PPD upper bound")
    ax.loglog(kap_plot, y95, "o-", color="#1f77b4", label="95% PPD upper bound")
    ax.loglog(kap_plot, y90, "^:", color="#2ca02c", label="90% PPD upper bound")
    ax.axhline(hier_bounds["inf"]["cl95"], color="#1f77b4", ls="--", lw=1.0, alpha=0.6, label=rf"Complete pooling ($\kappa\to\infty$): {hier_bounds['inf']['cl95']:.4f}")
    ax.set_xlabel(r"Hierarchical concentration $\kappa = a + b$ (smaller = less exchangeable)")
    ax.set_ylabel(r"Predictive upper bound on $f_{\rm NG}^{\rm new}$")
    ax.set_title(r"(a) Non-Exchangeability Penalty given $(0/31, 0/69)$")
    ax.set_ylim(1e-2, 1.0)
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(fontsize=7.6, loc="upper right", framealpha=0.92)

    ax = axes[1]
    fg = np.geomspace(1e-6, 0.1, 200)
    n95 = np.log(0.05) / np.log1p(-fg)
    n99 = np.log(0.01) / np.log1p(-fg)
    ax.loglog(fg, n95, "k-", lw=1.9, label="95% CL ($k=0$)")
    ax.loglog(fg, n99, "0.5", ls="--", lw=1.4, label="99% CL ($k=0$)")
    ax.scatter([bounds["Pooled_0_of_100"]["cp_95"]], [100], s=65, color="#1f77b4", zorder=5, label="Current pooled (0/100)")
    if "CMB_AH_2.0e-7" in gw_benchmarks:
        f2 = gw_benchmarks["CMB_AH_2.0e-7"]["fng_lisa_aa_pls_min"]
        f10 = gw_benchmarks["1.0e-10"]["fng_lisa_aa_pls_min"]
        ax.scatter([f10], [gw_benchmarks["1.0e-10"]["n_needed_to_rule_out_LISA_95"]], s=60, color="#ff7f0e", zorder=5, label=rf"LISA $G\mu=10^{{-10}}$ ($n={gw_benchmarks['1.0e-10']['n_needed_to_rule_out_LISA_95']:,}$)")
        ax.scatter([f2], [gw_benchmarks["CMB_AH_2.0e-7"]["n_needed_to_rule_out_LISA_95"]], s=60, color="#d62728", zorder=5, label=rf"LISA $G\mu=2\times 10^{{-7}}$ ($n={gw_benchmarks['CMB_AH_2.0e-7']['n_needed_to_rule_out_LISA_95']:,}$)")
    ax.set_xlim(1e-6, 0.12)
    ax.set_ylim(20, 5e6)
    ax.set_xlabel(r"Target upper bound on $f_{\rm NG}$")
    ax.set_ylabel(r"Required tracked network loops $n$ ($k=0$)")
    ax.set_title(r"(b) Brute-Force Sample Size vs LISA Detection Window")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(fontsize=7.6, loc="upper right", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig2_fng_exchangeability_and_samples.png", bbox_inches="tight")
    plt.close(fig)

    print("=== PC-014128 KEY RESULTS ===")
    print(f"H21 (0/31): CP95={bounds['H21_intersection_0_of_31']['cp_95']:.5f}, Jeff95={bounds['H21_intersection_0_of_31']['jeffreys_95']:.5f}, Unif95={bounds['H21_intersection_0_of_31']['uniform_95']:.5f}")
    print(f"BB25 (0/69): CP95={bounds['BB25_network_0_of_69']['cp_95']:.5f}, Jeff95={bounds['BB25_network_0_of_69']['jeffreys_95']:.5f}, Unif95={bounds['BB25_network_0_of_69']['uniform_95']:.5f}")
    print(f"Pooled (0/100): CP90={bounds['Pooled_0_of_100']['cp_90']:.5f}, CP95={bounds['Pooled_0_of_100']['cp_95']:.5f}, CP99={bounds['Pooled_0_of_100']['cp_99']:.5f}, Jeff95={bounds['Pooled_0_of_100']['jeffreys_95']:.5f}, Unif95={bounds['Pooled_0_of_100']['uniform_95']:.5f}")
    print(f"Pooled+IC sens (0/114): CP95={bounds['Pooled_incl_IC_sensitivity_0_of_114']['cp_95']:.5f}")
    print(f"BB25/H21 mean dt/L0: {bb_mean:.4f} (SE {bb_se:.4f}) vs {h21_mean:.4f} (SD {h21_sd_as_sd:.4f}, SE {h21_se_if_sd:.4f}) => ratio={bb_mean/h21_mean:.3f}, z_if_SD={z_if_sd:.2f}, z_if_SE={z_if_se:.2f}")
    print("Hier Beta-Binomial 95% PPD:", {k: round(v["cl95"], 4) for k, v in hier_bounds.items()})
    print(f"Max dt/L0={life_stats['dt_over_L0_max']:.4f}, Max N_osc={life_stats['n_osc_max']:.4f}, Wrap=[{life_stats['wrap_ratio_min']:.2f}, {life_stats['wrap_ratio_max']:.2f}], count(dt>1.5 dHL)={life_stats['count_dt_gt_1p5_dHL']}/69")
    print("Power-law f0 (95%) at 10^3 r_c:", [(r["p"], round(r["f0_cp95_at_1e3rc"], 5), round(r["implied_fNG_95"]["1e20"], 5)) for r in powerlaw_bounds])
    print("GW gap:", json.dumps(gw_benchmarks, indent=2))
    print(f"Outputs saved to {data_dir / 'fng_analysis.json'} and {fig_dir}")


if __name__ == "__main__":
    main()
