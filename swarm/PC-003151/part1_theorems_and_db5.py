#!/usr/bin/env python3
"""
Part 1 for PC-003151:
Exact Connor-Taylor/Kadomtsev & FWL Theorems + Comprehensive ITPA DB5.2.3
Size-Scaling, Collinearity, Omitted-Variable Bias, Two-Point SOL Proxy,
and Matched-Discharge Separatrix-Density Analysis.
"""
import json
import os
import numpy as np
import pandas as pd
import sympy as sp
from scipy.spatial.distance import cdist
from scipy.optimize import minimize_scalar
from scipy.stats import norm, chi2

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_PATH = os.path.join(SCRIPT_DIR, "data", "itpa_db5_std5_merged.csv")
OUT_JSON = os.path.join(SCRIPT_DIR, "results", "part1_results.json")

ENG_COLS = ["IP", "BT", "NEL", "PLTH", "RGEO", "DELTA1", "KAPPAA", "EPS", "MEFF"]
ITER_POINT = np.array([
    1.0,
    np.log(15.0),   # Ip [MA]
    np.log(5.3),    # Bt [T]
    np.log(10.3),   # nel [10^19 m^-3]
    np.log(87.0),   # Pl,th [MW] (Verdoolaege 2021 / IPB98 benchmark)
    np.log(6.2),    # Rgeo [m]
    np.log(1.48),   # 1 + delta
    np.log(1.7),    # kappa_a
    np.log(0.32),   # eps
    np.log(2.5),    # Meff
])


def verdoolaege_weights(toks):
    s = pd.Series(toks)
    vc = s.value_counts()
    nk = s.map(vc).values.astype(float)
    return 1.0 / (2.0 + np.sqrt(nk) / 4.0)


def wls_fit(df, cols=ENG_COLS, extra_Z=None, weight_mode="verdoolaege"):
    sub = df.copy()
    X_list = [np.ones(len(sub))]
    names = ["const"]
    for c in cols:
        X_list.append(np.log(np.abs(sub[c].values.astype(float))))
        names.append(c)
    if extra_Z is not None:
        for k, v in extra_Z.items():
            X_list.append(np.asarray(v, dtype=float))
            names.append(k)
    X = np.column_stack(X_list)
    y = np.log(sub["TAUTH"].values.astype(float))
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    X, y = X[mask], y[mask]
    toks = sub["TOK"].values[mask]
    shots = sub["SHOT"].values[mask]

    if weight_mode == "verdoolaege":
        w = verdoolaege_weights(toks)
    elif weight_mode == "ols":
        w = np.ones(len(y))
    elif weight_mode == "equal_tok":
        vc = pd.Series(toks).value_counts()
        w = 1.0 / pd.Series(toks).map(vc).values.astype(float)
    else:
        raise ValueError(weight_mode)

    sw = np.sqrt(w)
    Xw, yw = X * sw[:, None], y * sw
    XtWX = Xw.T @ Xw
    XtWX_inv = np.linalg.inv(XtWX)
    beta = XtWX_inv @ (Xw.T @ yw)
    pred = X @ beta
    res = y - pred
    rmse = float(np.sqrt(np.mean(res**2)))
    wrmse = float(np.sqrt(np.sum(w * res**2) / np.sum(w)))
    r2 = float(1.0 - np.sum(res**2) / np.sum((y - y.mean())**2))
    mdape = float(100.0 * np.median(np.abs(np.exp(pred) - np.exp(y)) / np.exp(y)))

    # Classical WLS SE
    dof = len(y) - X.shape[1]
    s2 = float(np.sum(w * res**2) / dof)
    se_ols = np.sqrt(np.diag(s2 * XtWX_inv))

    # Shot-clustered sandwich (Liang-Zeger / CR1) SE clustered by (TOK, SHOT)
    cluster_ids = pd.factorize(pd.Series(toks).astype(str) + "_" + pd.Series(shots).astype(str))[0]
    G = int(cluster_ids.max() + 1)
    scores = X * (w * res)[:, None]
    cluster_scores = np.zeros((G, X.shape[1]))
    np.add.at(cluster_scores, cluster_ids, scores)
    meat = cluster_scores.T @ cluster_scores
    dfc = (G / max(G - 1, 1)) * ((len(y) - 1) / max(dof, 1))
    cov_cr = dfc * (XtWX_inv @ meat @ XtWX_inv)
    se_cr = np.sqrt(np.maximum(np.diag(cov_cr), 0.0))

    tau_iter = float(np.exp(ITER_POINT @ beta)) if (extra_Z is None and list(cols) == ENG_COLS) else None

    return {
        "N": int(len(y)),
        "N_shots": G,
        "names": names,
        "beta": dict(zip(names, [float(b) for b in beta])),
        "alpha0": float(np.exp(beta[0])),
        "se_wls": dict(zip(names, [float(s) for s in se_ols])),
        "se_cluster": dict(zip(names, [float(s) for s in se_cr])),
        "rmse": rmse,
        "wrmse": wrmse,
        "r2": r2,
        "mdape": mdape,
        "tau_ITER": tau_iter,
        "_X": X, "_y": y, "_w": w, "_res": res, "_XtWX_inv": XtWX_inv,
        "_beta_vec": beta, "_toks": toks, "_shots": shots, "_mask": mask,
    }


def symbolic_theorems():
    """Verify exact Connor-Taylor/Kadomtsev identity and dimensionless <-> engineering Jacobians."""
    a_rho, a_beta, a_nu, a_q = sp.symbols("a_rho a_beta a_nu a_q", real=True)
    D = 1 - sp.Rational(1, 2) * a_rho - a_beta + 2 * a_nu
    e_I = sp.simplify((-a_nu - a_q) / D)
    e_B = sp.simplify((-1 - a_rho - 2 * a_beta + a_nu + a_q) / D)
    e_n = sp.simplify((-sp.Rational(1, 2) * a_rho + 3 * a_nu) / D)
    e_P = sp.simplify((sp.Rational(1, 2) * a_rho + a_beta - 2 * a_nu) / D)
    e_R = sp.simplify((-sp.Rational(5, 2) * a_rho - 3 * a_beta + 8 * a_nu + a_q) / D)

    # Exact Kadomtsev high-beta scale invariance identity:
    kad_expr = sp.Rational(5, 4) + sp.Rational(1, 4) * e_I + sp.Rational(5, 4) * e_B + 2 * e_n + sp.Rational(3, 4) * e_P
    kad_residual = sp.simplify(e_R - kad_expr)
    assert kad_residual == 0, f"Kadomtsev identity failed: {kad_residual}"

    # Inverse map: engineering (c_I, c_B, c_n, c_P, c_R) -> dimensionless (a_rho, a_beta, a_nu, a_q, a_RD)
    # where B*tau ~ rho*^a_rho * beta^a_beta * nu*^a_nu * q^a_q * R^a_RD
    c_I, c_B, c_n, c_P, c_R = sp.symbols("c_I c_B c_n c_P c_R", real=True)
    a_RD = sp.symbols("a_RD", real=True)
    # With a_RD included, eq for e_R adds + a_RD / D
    eqs = [
        sp.Eq(e_I, c_I),
        sp.Eq(e_B, c_B),
        sp.Eq(e_n, c_n),
        sp.Eq(e_P, c_P),
        sp.Eq(e_R + a_RD / D, c_R),
    ]
    inv_sol = sp.solve(eqs, [a_rho, a_beta, a_nu, a_q, a_RD], dict=True)[0]
    inv_sol = {str(k): sp.simplify(v) for k, v in inv_sol.items()}

    # Evaluate inverse map on IPB98(y,2), ITPA20, ITPA20-IL (verify Verdoolaege 2021 Table 13!)
    scalings = {
        "IPB98(y,2)": {"I": 0.93, "B": 0.15, "n": 0.41, "P": -0.69, "R": 1.97},
        "ITPA20":     {"I": 0.976, "B": 0.218, "n": 0.244, "P": -0.669, "R": 1.710},
        "ITPA20-IL":  {"I": 1.291, "B": -0.134, "n": 0.1473, "P": -0.6442, "R": 1.194},
    }
    inv_eval = {}
    kad_eval = {}
    for name, s in scalings.items():
        subs = {c_I: s["I"], c_B: s["B"], c_n: s["n"], c_P: s["P"], c_R: s["R"]}
        inv_eval[name] = {k: float(v.subs(subs)) for k, v in inv_sol.items()}
        r_kad = 1.25 + 0.25 * s["I"] + 1.25 * s["B"] + 2.0 * s["n"] + 0.75 * s["P"]
        kad_eval[name] = {
            "alpha_R_obs": s["R"],
            "alpha_R_Kadomtsev": float(r_kad),
            "Delta_Kad": float(s["R"] - r_kad),
        }

    # Exact Kadomtsev decomposition of Delta_alpha_R = ITPA20-IL - IPB98(y,2)
    s0, s1 = scalings["IPB98(y,2)"], scalings["ITPA20-IL"]
    kad_decomp = {
        "total_Delta_alpha_R": s1["R"] - s0["R"],
        "from_2_Delta_alpha_n": 2.0 * (s1["n"] - s0["n"]),
        "from_5_4_Delta_alpha_B": 1.25 * (s1["B"] - s0["B"]),
        "from_1_4_Delta_alpha_I": 0.25 * (s1["I"] - s0["I"]),
        "from_3_4_Delta_alpha_P": 0.75 * (s1["P"] - s0["P"]),
        "sum_Kadomtsev_terms": (
            2.0 * (s1["n"] - s0["n"]) + 1.25 * (s1["B"] - s0["B"])
            + 0.25 * (s1["I"] - s0["I"]) + 0.75 * (s1["P"] - s0["P"])
        ),
        "Delta_dim_residual": (s1["R"] - kad_eval["ITPA20-IL"]["alpha_R_Kadomtsev"]) - (s0["R"] - kad_eval["IPB98(y,2)"]["alpha_R_Kadomtsev"]),
    }

    # Sensitivities at gyro-Bohm reference (-2.7, 0.0, -0.2, -2.5) and IPB98 reference (-2.7, -0.9, -0.01, -3.0)
    sens = {}
    for label, pt in [
        ("gyroBohm_nu02", {a_rho: -2.7, a_beta: 0.0, a_nu: -0.2, a_q: -2.5}),
        ("IPB98_dim", {a_rho: -2.7, a_beta: -0.9, a_nu: -0.01, a_q: -3.0}),
    ]:
        sens[label] = {}
        for v in [a_rho, a_beta, a_nu, a_q]:
            sens[label][str(v)] = {
                "dR": float(sp.diff(e_R, v).subs(pt)),
                "dI": float(sp.diff(e_I, v).subs(pt)),
                "dB": float(sp.diff(e_B, v).subs(pt)),
                "dn": float(sp.diff(e_n, v).subs(pt)),
                "dP": float(sp.diff(e_P, v).subs(pt)),
                "d_RplusI": float(sp.diff(e_R + e_I, v).subs(pt)),
            }

    # Exact Connor-Taylor high-beta collisional scaling exponents of edge predictors
    # (B -> lam, R -> lam^(-4/5), T -> lam^(2/5), n -> lam^(8/5), I -> lam^(1/5))
    lam_ct = sp.Symbol("lam_ct", positive=True)
    ct_exps = {
        "n_e_sep": str(sp.simplify(sp.log(lam_ct**sp.Rational(8, 5), lam_ct))),
        "f_sep_GW": str(sp.simplify(sp.log((lam_ct**sp.Rational(8, 5)) / (lam_ct**sp.Rational(1, 5) / (lam_ct**(-sp.Rational(4, 5)))**2), lam_ct))),
        "n_sepN_ratio": str(sp.simplify(sp.log((lam_ct**sp.Rational(8, 5)) / (lam_ct**sp.Rational(8, 5)), lam_ct))),
    }
    # Under exact Kadomtsev invariance (alpha_RD = 0), all 4 dimensionless exponents depend ONLY on (alpha_I, alpha_B, alpha_n, alpha_P)
    inv_within = sp.solve([
        sp.Eq(c_I, e_I), sp.Eq(c_B, e_B), sp.Eq(c_n, e_n), sp.Eq(c_P, e_P),
    ], [a_rho, a_beta, a_nu, a_q])

    return {
        "kadomtsev_identity_residual": int(kad_residual),
        "connor_taylor_edge_scaling_exponents": ct_exps,
        "within_device_dimensionless_formulas": {str(k): str(sp.simplify(v)) for k, v in inv_within.items()},
        "forward_formulas": {"I": str(e_I), "B": str(e_B), "n": str(e_n), "P": str(e_P), "R": str(e_R), "R+I": str(sp.simplify(e_R + e_I))},
        "inverse_formulas": {k: str(v) for k, v in inv_sol.items()},
        "inverse_eval": inv_eval,
        "kadomtsev_eval": kad_eval,
        "kadomtsev_decomp_IPB98_to_ITPA20IL": kad_decomp,
        "sensitivities": sens,
    }


def add_physics_columns(df):
    d = df.copy()
    ip = d["IP"].abs().values
    bt = d["BT"].abs().values
    nel = d["NEL"].values      # 10^19 m^-3
    pl = d["PLTH"].values      # MW
    R = d["RGEO"].values       # m
    d1 = d["DELTA1"].values
    ka = d["KAPPAA"].values
    eps = d["EPS"].values
    M = d["MEFF"].values
    a = R * eps
    tau = d["TAUTH"].values

    d["H98"] = tau / (0.0562 * ip**0.93 * bt**0.15 * nel**0.41 * pl**(-0.69) * R**1.97 * ka**0.78 * eps**0.58 * M**0.19)
    d["H20"] = tau / (0.0670 * ip**1.291 * bt**(-0.134) * nel**0.1473 * pl**(-0.6442) * R**1.194 * d1**0.560 * ka**0.673 * M**0.302)

    nGW_19 = 10.0 * ip / (np.pi * a**2)
    d["nGW_19"] = nGW_19
    d["f_GW"] = nel / nGW_19

    # Strict NESEP hygiene: exclude NaN and placeholder 0.0 values
    d["NESEP_19"] = np.where(d["NESEP"].notna() & (d["NESEP"] > 0), d["NESEP"].values / 1e19, np.nan)
    d["f_sep_GW"] = d["NESEP_19"] / nGW_19
    d["nesep_nel"] = d["NESEP_19"] / nel

    # Core density peaking NE0/NEL (excluding unphysical diagnostic outliers outside [0.6, 3.5])
    ne_pk = np.where(d["NE0"].notna() & (d["NE0"] > 0), (d["NE0"].values / 1e19) / nel, np.nan)
    ne_pk = np.where((ne_pk >= 0.6) & (ne_pk <= 3.5), ne_pk, np.nan)
    d["ne_peak"] = ne_pk

    # Dimensionless plasma variables (Verdoolaege 2021 Eq 1a-1d convention)
    V = 2.0 * np.pi**2 * R * a**2 * ka
    T_keV = (pl * tau) / (3.0 * (0.88 * nel) * 1.60218e-3 * V)
    q_cyl = 5.0 * a**2 * bt * ka / (R * ip)
    d["T_keV"] = T_keV
    d["q_cyl"] = q_cyl
    d["rho_star"] = 4.57e-3 * np.sqrt(M * T_keV) / (a * bt)
    d["beta_t"] = 0.8053 * (0.88 * nel) * T_keV / (bt**2)
    d["nu_star"] = 0.0177 * q_cyl * R * (0.88 * nel / 10.0) / (eps**1.5 * T_keV**2)

    # Eich & Manz (2021 NF 61 086017) Spitzer-Harm Two-Point Model Te,sep and SepOS alpha_t
    B_pol = 0.2 * ip / (a * np.sqrt(0.5 * (1.0 + ka**2)))
    lambda_q = 0.63e-3 * B_pol**(-1.19)
    L_par = np.pi * q_cyl * R
    q_par = (pl * 1e6) / (4.0 * np.pi * R * lambda_q * (B_pol / bt))
    Te_sep_eV = ((7.0 / 2.0) * q_par * L_par / 2000.0)**(2.0 / 7.0)
    d["B_pol"] = B_pol
    d["Te_sep_eV"] = Te_sep_eV
    d["alpha_t"] = 3.13e-18 * R * (q_cyl**2) * (d["NESEP_19"] * 1e19) / (Te_sep_eV**2) * 1.5

    d["is_metal_new"] = d["TOK"].isin(["AUGW", "JETILW"]).astype(float)
    d["is_highZ"] = d["TOK"].isin(["AUGW", "JETILW", "CMOD"]).astype(float)
    d["f_rad"] = np.where(d["PRAD"].notna() & (d["PRAD"] > 0), (d["PRAD"] / 1e6) / (pl + d["PRAD"] / 1e6), np.nan)
    return d


def fwl_ovb_decomposition(df, Z_dict, weight_mode="verdoolaege"):
    """Exact Frisch-Waugh-Lovell OVB decomposition under WLS/OLS."""
    sub = df.copy()
    Z_names = list(Z_dict.keys())
    for k, v in Z_dict.items():
        sub[f"_Z_{k}"] = np.asarray(v, dtype=float)
    mask = np.isfinite(sub["TAUTH"].values)
    for c in ENG_COLS:
        mask &= np.isfinite(np.log(np.abs(sub[c].values)))
    for k in Z_names:
        mask &= np.isfinite(sub[f"_Z_{k}"].values)
    sub = sub[mask].copy()

    r_short = wls_fit(sub, ENG_COLS, None, weight_mode=weight_mode)
    r_ext = wls_fit(sub, ENG_COLS, {k: sub[f"_Z_{k}"].values for k in Z_names}, weight_mode=weight_mode)

    X = r_short["_X"]
    w = r_short["_w"]
    Z = np.column_stack([sub[f"_Z_{k}"].values for k in Z_names])
    sw = np.sqrt(w)
    Xw, Zw = X * sw[:, None], Z * sw[:, None]
    Lambda = np.linalg.lstsq(Xw, Zw, rcond=None)[0]  # (p x q) auxiliary regression of Z on X

    b_short = r_short["_beta_vec"]
    b_ext = r_ext["_beta_vec"][:X.shape[1]]
    gamma = r_ext["_beta_vec"][X.shape[1]:]
    ovb_total = Lambda @ gamma
    fwl_err = float(np.max(np.abs((b_short - b_ext) - ovb_total)))
    assert fwl_err < 1e-11, f"FWL identity violated: {fwl_err}"

    # Per-variable exact OVB contribution: Lambda[:, j] * gamma[j]
    per_var_ovb = {}
    for j, zn in enumerate(Z_names):
        per_var_ovb[zn] = dict(zip(["const"] + ENG_COLS, [float(x) for x in (Lambda[:, j] * gamma[j])]))

    return {
        "N": r_short["N"],
        "N_shots": r_short["N_shots"],
        "fwl_identity_max_err": fwl_err,
        "rmse_short": r_short["rmse"],
        "rmse_ext": r_ext["rmse"],
        "r2_short": r_short["r2"],
        "r2_ext": r_ext["r2"],
        "short_beta": r_short["beta"],
        "short_se_cluster": r_short["se_cluster"],
        "ext_beta": {k: r_ext["beta"][k] for k in ["const"] + ENG_COLS},
        "ext_se_cluster": {k: r_ext["se_cluster"][k] for k in ["const"] + ENG_COLS},
        "gamma": {k: r_ext["beta"][k] for k in Z_names},
        "gamma_se_cluster": {k: r_ext["se_cluster"][k] for k in Z_names},
        "ovb_short_minus_ext": dict(zip(["const"] + ENG_COLS, [float(x) for x in ovb_total])),
        "per_var_ovb": per_var_ovb,
        "auxiliary_Lambda_RGEO": {zn: float(Lambda[5, j]) for j, zn in enumerate(Z_names)},
    }


def shot_cluster_bootstrap_wls(df, Z_dict=None, n_boot=1000, seed=42):
    """Cluster-by-(TOK, SHOT) bootstrap preserving tokamak strata."""
    rng = np.random.default_rng(seed)
    sub = df.copy()
    Z_names = list(Z_dict.keys()) if Z_dict else []
    if Z_dict:
        for k, v in Z_dict.items():
            sub[f"_Z_{k}"] = np.asarray(v, dtype=float)
    mask = np.isfinite(sub["TAUTH"].values)
    for c in ENG_COLS:
        mask &= np.isfinite(np.log(np.abs(sub[c].values)))
    for k in Z_names:
        mask &= np.isfinite(sub[f"_Z_{k}"].values)
    sub = sub[mask].reset_index(drop=True)

    X_list = [np.ones(len(sub))] + [np.log(np.abs(sub[c].values)) for c in ENG_COLS]
    for k in Z_names:
        X_list.append(sub[f"_Z_{k}"].values)
    X = np.column_stack(X_list)
    y = np.log(sub["TAUTH"].values)
    names = ["const"] + ENG_COLS + Z_names

    # Group indices by tokamak -> list of shot index arrays
    tok_shots = {}
    for tok, g in sub.groupby("TOK"):
        shot_groups = [idx.values for _, idx in g.groupby("SHOT").groups.items()]
        tok_shots[tok] = shot_groups

    betas = np.zeros((n_boot, X.shape[1]))
    for b in range(n_boot):
        idx_all = []
        w_all = []
        for tok, sgroups in tok_shots.items():
            chosen = rng.integers(0, len(sgroups), size=len(sgroups))
            idx_t = np.concatenate([sgroups[c] for c in chosen])
            wt = 1.0 / (2.0 + np.sqrt(len(idx_t)) / 4.0)
            idx_all.append(idx_t)
            w_all.append(np.full(len(idx_t), wt))
        idx = np.concatenate(idx_all)
        w = np.concatenate(w_all)
        sw = np.sqrt(w)
        betas[b] = np.linalg.lstsq(X[idx] * sw[:, None], y[idx] * sw, rcond=None)[0]

    out = {}
    for j, nm in enumerate(names):
        out[nm] = {
            "mean": float(np.mean(betas[:, j])),
            "std": float(np.std(betas[:, j])),
            "ci95": [float(np.percentile(betas[:, j], 2.5)), float(np.percentile(betas[:, j], 97.5))],
        }
    return out


def collinearity_and_influence(mil):
    res = wls_fit(mil, ENG_COLS, None, weight_mode="verdoolaege")
    X, y, w, e = res["_X"], res["_y"], res["_w"], res["_res"]
    XtWX_inv = res["_XtWX_inv"]

    # Weighted correlation matrix, VIFs, and SVD eigenmodes of ENG_COLS
    Xp = X[:, 1:]
    wn = w / np.sum(w)
    mu = np.sum(wn[:, None] * Xp, axis=0)
    Xc = Xp - mu
    cov = (Xc * wn[:, None]).T @ Xc
    sd = np.sqrt(np.diag(cov))
    corr = cov / np.outer(sd, sd)
    vifs = np.diag(np.linalg.inv(corr))
    eigvals, eigvecs = np.linalg.eigh(corr)

    # Exact WLS leave-one-out DFBETA for alpha_R (col index 5)
    H_diag = np.sum((X @ XtWX_inv) * X, axis=1) * w
    dfbeta_R = (X @ XtWX_inv[:, 5]) * w * e / (1.0 - H_diag)

    # Hall-Verdoolaege influence subset scan
    idx_sort = np.argsort(dfbeta_R)
    hv_scan = []
    for frac in [0.05, 0.10, 0.17, 0.20, 0.25]:
        k = int(frac * len(mil))
        drop_idx = idx_sort[:k]
        keep_idx = idx_sort[k:]
        Xk, yk, wk = X[keep_idx], y[keep_idx], w[keep_idx]
        bk = np.linalg.lstsq(Xk * np.sqrt(wk)[:, None], yk * np.sqrt(wk), rcond=None)[0]
        drop_df = mil.iloc[drop_idx]
        keep_df = mil.iloc[keep_idx]
        hv_scan.append({
            "frac_dropped": frac,
            "N_dropped": k,
            "alpha_R_after": float(bk[5]),
            "alpha_I_after": float(bk[1]),
            "alpha_B_after": float(bk[2]),
            "alpha_n_after": float(bk[3]),
            "alpha_R_plus_I_after": float(bk[5] + bk[1]),
            "dropped_med_nu_star": float(drop_df["nu_star"].median()),
            "kept_med_nu_star": float(keep_df["nu_star"].median()),
            "dropped_highZ_frac": float(drop_df["is_highZ"].mean()),
            "dropped_top_toks": drop_df["TOK"].value_counts().head(6).to_dict(),
        })

    # Leave-One-Tokamak-Out (LOTO)
    loto = {}
    for tok in sorted(mil["TOK"].unique()):
        sub = mil[mil["TOK"] != tok]
        rt = wls_fit(sub, ENG_COLS, None, weight_mode="verdoolaege")
        loto[tok] = {
            "N_dropped": int(len(mil) - len(sub)),
            "alpha_R": rt["beta"]["RGEO"],
            "delta_alpha_R": rt["beta"]["RGEO"] - res["beta"]["RGEO"],
            "alpha_I": rt["beta"]["IP"],
            "alpha_n": rt["beta"]["NEL"],
            "alpha_P": rt["beta"]["PLTH"],
            "tau_ITER": rt["tau_ITER"],
        }

    # Within-tokamak vs Between-tokamak (Simpson's paradox) decomposition
    within_cols = ["IP", "BT", "NEL", "PLTH", "DELTA1", "KAPPAA", "MEFF"]
    tok_list = sorted(mil["TOK"].unique())
    D_tok = np.column_stack([(mil["TOK"].values == t).astype(float) for t in tok_list])
    Xw_in = np.column_stack([np.log(np.abs(mil[c].values)) for c in within_cols] + [D_tok])
    sw = np.sqrt(w)
    b_fe = np.linalg.lstsq(Xw_in * sw[:, None], y * sw, rcond=None)[0]
    b_within = dict(zip(within_cols, [float(v) for v in b_fe[:len(within_cols)]]))
    tok_fe = dict(zip(tok_list, [float(v) for v in b_fe[len(within_cols):]]))

    vc = mil["TOK"].value_counts()
    tok_rows = []
    for t in tok_list:
        gt = mil[mil["TOK"] == t]
        tok_rows.append({
            "TOK": t, "N": int(vc[t]), "FE": tok_fe[t],
            "lnR": float(np.log(gt["RGEO"]).mean()),
            "lnEPS": float(np.log(gt["EPS"]).mean()),
            "w_tot": float(vc[t] / (2.0 + np.sqrt(vc[t]) / 4.0)),
            "is_metal_new": 1.0 if t in ("AUGW", "JETILW") else 0.0,
        })
    tdf = pd.DataFrame(tok_rows)
    Xt_all = np.column_stack([np.ones(len(tdf)), tdf["lnR"], tdf["lnEPS"]])
    Xt_met = np.column_stack([np.ones(len(tdf)), tdf["lnR"], tdf["lnEPS"], tdf["is_metal_new"]])
    wt = tdf["w_tot"].values
    b_btw_w = np.linalg.lstsq(Xt_all * np.sqrt(wt)[:, None], tdf["FE"].values * np.sqrt(wt), rcond=None)[0]
    b_btw_eq = np.linalg.lstsq(Xt_all, tdf["FE"].values, rcond=None)[0]
    b_btw_met = np.linalg.lstsq(Xt_met * np.sqrt(wt)[:, None], tdf["FE"].values * np.sqrt(wt), rcond=None)[0]

    # Ridge regularization trace in standardized predictor space (diagnosing collinearity instability)
    ridge_trace = []
    yc = y - np.sum(wn * y)
    Xs = Xc / sd[None, :]
    Xsw = Xs * np.sqrt(wn)[:, None]
    ycw = yc * np.sqrt(wn)
    for lam in [0.0, 1e-4, 1e-3, 1e-2, 5e-2, 1e-1]:
        b_std = np.linalg.solve(Xsw.T @ Xsw + lam * np.eye(len(ENG_COLS)), Xsw.T @ ycw)
        b_orig = b_std / sd
        ridge_trace.append({
            "lambda": lam,
            "alpha_R": float(b_orig[4]),
            "alpha_I": float(b_orig[0]),
            "alpha_B": float(b_orig[1]),
            "alpha_n": float(b_orig[2]),
            "alpha_P": float(b_orig[3]),
            "alpha_R_plus_I": float(b_orig[4] + b_orig[0]),
        })

    return {
        "condition_number_corr": float(eigvals[-1] / eigvals[0]),
        "vifs": dict(zip(ENG_COLS, [float(v) for v in vifs])),
        "smallest_eigenvalue": float(eigvals[0]),
        "smallest_eigenvector": dict(zip(ENG_COLS, [float(v) for v in eigvecs[:, 0]])),
        "second_smallest_eigenvalue": float(eigvals[1]),
        "second_smallest_eigenvector": dict(zip(ENG_COLS, [float(v) for v in eigvecs[:, 1]])),
        "dfbeta_R_sum_by_tok": mil.assign(dfbeta_R=dfbeta_R).groupby("TOK")["dfbeta_R"].sum().round(5).to_dict(),
        "hall_verdoolaege_influence_scan": hv_scan,
        "loto": loto,
        "within_tokamak_exponents": b_within,
        "tokamak_fixed_effects": tok_rows,
        "between_tokamak": {
            "weighted_alpha_R": float(b_btw_w[1]), "weighted_alpha_eps": float(b_btw_w[2]),
            "equal_tok_alpha_R": float(b_btw_eq[1]), "equal_tok_alpha_eps": float(b_btw_eq[2]),
            "metal_adjusted_alpha_R": float(b_btw_met[1]), "metal_offset": float(b_btw_met[3]),
        },
        "ridge_trace": ridge_trace,
    }


def matched_discharge_analysis(mil):
    """Strict covariate-matched pair analyses: cross-wall (AUGW vs AUG, JETILW vs JET) and within-device NESEP scans."""
    rng = np.random.default_rng(123)
    match_cols = ["IP", "BT", "NEL", "PLTH", "DELTA1", "KAPPAA", "MEFF"]
    out = {"cross_wall": {}, "within_device_nesep": {}, "regime_stratification": {}}

    # 1. Cross-wall matching: AUGW vs AUG, JETILW vs JET
    for t_ref, t_met in [("AUG", "AUGW"), ("JET", "JETILW")]:
        d1 = mil[mil["TOK"] == t_ref].reset_index(drop=True)
        d2 = mil[mil["TOK"] == t_met].reset_index(drop=True)
        Z1 = np.column_stack([np.log(np.abs(d1[c].values)) for c in match_cols])
        Z2 = np.column_stack([np.log(np.abs(d2[c].values)) for c in match_cols])
        D = cdist(Z2, Z1, metric="euclidean")
        best_j = np.argmin(D, axis=1)
        max_rel = np.max(np.abs(Z2 - Z1[best_j]), axis=1)

        res_t = {}
        for tol in [0.10, 0.15, 0.20]:
            ok = max_rel <= tol
            if ok.sum() < 10:
                continue
            tau_rat = d2.loc[ok, "TAUTH"].values / d1.loc[best_j[ok], "TAUTH"].values
            h20_rat = d2.loc[ok, "H20"].values / d1.loc[best_j[ok], "H20"].values
            # Shot-clustered bootstrap CI on median H20 ratio
            shots2 = d2.loc[ok, "SHOT"].values
            uniq_s = np.unique(shots2)
            boot_med = []
            for _ in range(500):
                cs = rng.choice(uniq_s, size=len(uniq_s), replace=True)
                vals = np.concatenate([h20_rat[shots2 == s] for s in cs])
                boot_med.append(np.median(vals))
            entry = {
                "N_pairs": int(ok.sum()),
                "N_met_shots": int(len(uniq_s)),
                "median_tau_ratio": float(np.median(tau_rat)),
                "median_H20_ratio": float(np.median(h20_rat)),
                "H20_ratio_ci95": [float(np.percentile(boot_med, 2.5)), float(np.percentile(boot_med, 97.5))],
                "mean_dln_H20": float(np.mean(np.log(h20_rat))),
            }
            # Check NESEP pairs where both have NESEP > 0
            f1 = d1.loc[best_j[ok], "f_sep_GW"].values
            f2 = d2.loc[ok, "f_sep_GW"].values
            both_s = np.isfinite(f1) & np.isfinite(f2)
            if both_s.sum() >= 20:
                dx = np.log(f2[both_s] / f1[both_s])
                dy = np.log(h20_rat[both_s])
                slp, ic = np.polyfit(dx, dy, 1)
                # Bootstrap slope by shot
                s_sub = shots2[both_s]
                us = np.unique(s_sub)
                bslps = []
                for _ in range(500):
                    cs = rng.choice(us, size=len(us), replace=True)
                    ix = np.concatenate([np.where(s_sub == s)[0] for s in cs])
                    if np.std(dx[ix]) > 1e-6:
                        bslps.append(np.polyfit(dx[ix], dy[ix], 1)[0])
                entry["nesep_pairs"] = {
                    "N_both_nesep": int(both_s.sum()),
                    "median_fsep_ratio": float(np.median(f2[both_s] / f1[both_s])),
                    "slope_dlnH20_dlnfsep": float(slp),
                    "slope_ci95": [float(np.percentile(bslps, 2.5)), float(np.percentile(bslps, 97.5))],
                    "intercept_pure_wall": float(ic),
                    "corr_r": float(np.corrcoef(dx, dy)[0, 1]),
                }
            # Check FUELRATE pairs
            g1 = d1.loc[best_j[ok], "FUELRATE"].values
            g2 = d2.loc[ok, "FUELRATE"].values
            both_g = np.isfinite(g1) & np.isfinite(g2) & (g1 > 0) & (g2 > 0)
            if both_g.sum() >= 20:
                dx = np.log(g2[both_g] / g1[both_g])
                dy = np.log(h20_rat[both_g])
                slp, ic = np.polyfit(dx, dy, 1)
                entry["fuel_pairs"] = {
                    "N_both_fuel": int(both_g.sum()),
                    "median_fuel_ratio": float(np.median(g2[both_g] / g1[both_g])),
                    "slope_dlnH20_dlnfuel": float(slp),
                    "intercept": float(ic),
                    "corr_r": float(np.corrcoef(dx, dy)[0, 1]),
                }
            res_t[f"tol_{tol:.2f}"] = entry
        out["cross_wall"][f"{t_met}_vs_{t_ref}"] = res_t

    # 2. Within-device strictly covariate-matched NESEP pairs (eliminating wall & cross-machine confounding!)
    def _eval_within_pairs(g_in, tol=0.12, var_col="f_sep_GW", fc=0.10, n_boot=2000, seed_val=123):
        g = g_in.reset_index(drop=True)
        Z = np.column_stack([np.log(np.abs(g[c].values)) for c in match_cols])
        D_inf = np.max(np.abs(Z[:, None, :] - Z[None, :, :]), axis=2)
        fvar = g[var_col].values
        h20 = g["H20"].values
        tau = g["TAUTH"].values
        shots = g["SHOT"].values

        ii, jj = np.where(np.triu(D_inf <= tol, k=1))
        diff_shot = shots[ii] != shots[jj]
        ii, jj = ii[diff_shot], jj[diff_shot]
        swap = fvar[ii] > fvar[jj]
        i0 = np.where(swap, jj, ii)
        j0 = np.where(swap, ii, jj)
        dln_f = np.log(fvar[j0] / fvar[i0])
        keep = dln_f >= 0.25
        i0, j0, dln_f = i0[keep], j0[keep], dln_f[keep]
        dln_h = np.log(h20[j0] / h20[i0])
        dln_t = np.log(tau[j0] / tau[i0])

        slp_h = float(np.sum(dln_f * dln_h) / np.sum(dln_f**2))
        slp_t = float(np.sum(dln_f * dln_t) / np.sum(dln_f**2))

        low_m = (fvar[j0] < fc)
        high_m = (fvar[i0] >= fc)
        strad_m = (~low_m) & (~high_m)

        slp_lo = float(np.sum(dln_f[low_m] * dln_h[low_m]) / np.sum(dln_f[low_m]**2)) if low_m.sum() >= 5 else None
        slp_hi = float(np.sum(dln_f[high_m] * dln_h[high_m]) / np.sum(dln_f[high_m]**2)) if high_m.sum() >= 5 else None
        slp_st = float(np.sum(dln_f[strad_m] * dln_h[strad_m]) / np.sum(dln_f[strad_m]**2)) if strad_m.sum() >= 5 else None
        slp_diff = float(slp_hi - slp_lo) if (slp_hi is not None and slp_lo is not None) else None

        n_sh_lo = int(len(np.unique(np.concatenate([shots[i0[low_m]], shots[j0[low_m]]])))) if low_m.sum() > 0 else 0
        n_sh_hi = int(len(np.unique(np.concatenate([shots[i0[high_m]], shots[j0[high_m]]])))) if high_m.sum() > 0 else 0

        # Vectorized two-way dyadic shot-cluster bootstrap over unique shots (Cameron-Gelbach-Miller)
        rng_b = np.random.default_rng(seed_val)
        uniq_sh = np.unique(shots)
        sh_map = {s: idx for idx, s in enumerate(uniq_sh)}
        si = np.array([sh_map[s] for s in shots[i0]], dtype=np.int64)
        sj = np.array([sh_map[s] for s in shots[j0]], dtype=np.int64)
        S = len(uniq_sh)
        f2 = dln_f * dln_f
        fh = dln_f * dln_h
        # Continuous slope-vs-midpoint quadratic curvature using 100% of matched pairs:
        # dln_h = b0 * dln_f + b1 * (f_mid - ln fc) * dln_f
        fmid = 0.5 * (np.log(fvar[i0]) + np.log(fvar[j0])) - np.log(fc)
        x2 = fmid * dln_f
        a11_0 = float(np.sum(f2))
        a12_0 = float(np.sum(dln_f * x2))
        a22_0 = float(np.sum(x2 * x2))
        r1_0 = float(np.sum(fh))
        r2_0 = float(np.sum(x2 * dln_h))
        det_0 = a11_0 * a22_0 - a12_0 * a12_0
        b0_quad = float((a22_0 * r1_0 - a12_0 * r2_0) / det_0) if det_0 > 1e-18 else None
        b1_quad = float((-a12_0 * r1_0 + a11_0 * r2_0) / det_0) if det_0 > 1e-18 else None

        f_x2 = dln_f * x2
        x2_2 = x2 * x2
        x2_h = x2 * dln_h

        b_all, b_lo, b_hi, b_st, b_diff, b_q0, b_q1 = [], [], [], [], [], [], []
        for _ in range(n_boot):
            counts = np.bincount(rng_b.integers(0, S, size=S), minlength=S)
            w_dyad = counts[si] * counts[sj]
            den_a = float(np.sum(w_dyad * f2))
            if den_a > 0.0:
                num_a = float(np.sum(w_dyad * fh))
                b_all.append(num_a / den_a)
                a12 = float(np.sum(w_dyad * f_x2))
                a22 = float(np.sum(w_dyad * x2_2))
                det = den_a * a22 - a12 * a12
                if det > 1e-12 * den_a * a22 and a22 > 0.0:
                    r2 = float(np.sum(w_dyad * x2_h))
                    b_q0.append((a22 * num_a - a12 * r2) / det)
                    b_q1.append((-a12 * num_a + den_a * r2) / det)
            s_l = np.nan
            if low_m.sum() >= 5:
                den_l = float(np.sum(w_dyad[low_m] * f2[low_m]))
                if den_l > 0.0:
                    s_l = float(np.sum(w_dyad[low_m] * fh[low_m]) / den_l)
                    b_lo.append(s_l)
            s_h = np.nan
            if high_m.sum() >= 5:
                den_h = float(np.sum(w_dyad[high_m] * f2[high_m]))
                if den_h > 0.0:
                    s_h = float(np.sum(w_dyad[high_m] * fh[high_m]) / den_h)
                    b_hi.append(s_h)
            if strad_m.sum() >= 5:
                den_s = float(np.sum(w_dyad[strad_m] * f2[strad_m]))
                if den_s > 0.0:
                    b_st.append(float(np.sum(w_dyad[strad_m] * fh[strad_m]) / den_s))
            if np.isfinite(s_l) and np.isfinite(s_h):
                b_diff.append(s_h - s_l)

        def _ci(arr):
            if len(arr) < 20:
                return None
            return [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))]

        ci_diff = _ci(b_diff)
        ci_q1 = _ci(b_q1)
        return {
            "N_matched_pairs": int(len(i0)),
            "unique_shots_involved": int(len(np.unique(np.concatenate([shots[i0], shots[j0]])))),
            "slope_dlnH20_dlnfsep": slp_h,
            "slope_dlnTAUTH_dlnfsep": slp_t,
            "slope_ci95": _ci(b_all),
            "median_ratio_H20": float(np.median(h20[j0] / h20[i0])),
            "median_ratio_fsep": float(np.median(fvar[j0] / fvar[i0])),
            "N_low_regime_pairs": int(low_m.sum()),
            "N_low_regime_shots": n_sh_lo,
            "slope_low_regime": slp_lo,
            "slope_low_ci95": _ci(b_lo),
            "valid_boot_low": int(len(b_lo)),
            "N_high_regime_pairs": int(high_m.sum()),
            "N_high_regime_shots": n_sh_hi,
            "slope_high_regime": slp_hi,
            "slope_high_ci95": _ci(b_hi),
            "valid_boot_high": int(len(b_hi)),
            "N_straddling_pairs": int(strad_m.sum()),
            "slope_straddling": slp_st,
            "slope_straddling_ci95": _ci(b_st),
            "slope_high_minus_low": slp_diff,
            "slope_high_minus_low_ci95": ci_diff,
            "valid_boot_diff": int(len(b_diff)),
            "high_minus_low_excludes_zero": bool(ci_diff is not None and (ci_diff[1] < 0.0 or ci_diff[0] > 0.0)),
            "quad_slope_at_fc": b0_quad,
            "quad_slope_at_fc_ci95": _ci(b_q0),
            "quad_curvature_b1": b1_quad,
            "quad_curvature_b1_ci95": ci_q1,
            "quad_curvature_excludes_zero": bool(ci_q1 is not None and (ci_q1[1] < 0.0 or ci_q1[0] > 0.0)),
            "n_boot": int(n_boot),
        }

    out["within_device_cutoff_sensitivity"] = {}
    out["within_device_tol_sensitivity"] = {}
    out["within_device_nsepN"] = {}
    for idx_t, tok in enumerate(["AUG", "AUGW", "JETILW"]):
        g = mil[(mil["TOK"] == tok) & mil["f_sep_GW"].notna()].reset_index(drop=True)
        out["within_device_nesep"][tok] = _eval_within_pairs(g, tol=0.12, var_col="f_sep_GW", fc=0.10, n_boot=2000, seed_val=123 + idx_t)
        # Same matched-pair analysis using Kotschenreuther et al.'s n_sepN = n_e,sep / n_bar
        r_nsepN = _eval_within_pairs(g, tol=0.12, var_col="nesep_nel", fc=0.18, n_boot=1000, seed_val=223 + idx_t)
        out["within_device_nsepN"][tok] = {
            "N_matched_pairs": r_nsepN["N_matched_pairs"],
            "slope_dlnH20_dln_nsepN": r_nsepN["slope_dlnH20_dlnfsep"],
            "slope_ci95": r_nsepN["slope_ci95"],
        }
        # Cutoff sensitivity across f_c = 0.08, 0.10, 0.12, 0.14
        cut_d = {}
        for j_c, fc in enumerate([0.08, 0.10, 0.12, 0.14]):
            rc = _eval_within_pairs(g, tol=0.12, var_col="f_sep_GW", fc=fc, n_boot=1000, seed_val=300 + 10 * idx_t + j_c)
            cut_d[f"fc_{fc:.2f}"] = {
                "N_low": rc["N_low_regime_pairs"],
                "slope_low": rc["slope_low_regime"],
                "ci95_low": rc["slope_low_ci95"],
                "N_high": rc["N_high_regime_pairs"],
                "slope_high": rc["slope_high_regime"],
                "ci95_high": rc["slope_high_ci95"],
                "high_minus_low": rc["slope_high_minus_low"],
                "ci95_high_minus_low": rc["slope_high_minus_low_ci95"],
                "excludes_zero": rc["high_minus_low_excludes_zero"],
            }
        out["within_device_cutoff_sensitivity"][tok] = cut_d
        # Matching tolerance sensitivity (tol = 0.10, 0.12, 0.15)
        tol_d = {}
        for j_tl, tl in enumerate([0.10, 0.12, 0.15]):
            rt = _eval_within_pairs(g, tol=tl, var_col="f_sep_GW", fc=0.10, n_boot=1000, seed_val=400 + 10 * idx_t + j_tl)
            tol_d[f"tol_{tl:.2f}"] = {
                "N_pairs": rt["N_matched_pairs"],
                "slope_all": rt["slope_dlnH20_dlnfsep"],
                "ci95_all": rt["slope_ci95"],
                "N_low": rt["N_low_regime_pairs"],
                "slope_low": rt["slope_low_regime"],
                "N_high": rt["N_high_regime_pairs"],
                "slope_high": rt["slope_high_regime"],
                "high_minus_low": rt["slope_high_minus_low"],
                "ci95_high_minus_low": rt["slope_high_minus_low_ci95"],
            }
        out["within_device_tol_sensitivity"][tok] = tol_d

    # Leave-one-shot-out (LOSO) jackknife & disjoint 1-to-1 shot matching (independent check of hub-shot leverage)
    disj_and_jk = {}
    for tok in ["AUG", "AUGW", "JETILW"]:
        g = mil[(mil["TOK"] == tok) & mil["f_sep_GW"].notna()].reset_index(drop=True)
        Z = np.column_stack([np.log(np.abs(g[c].values)) for c in match_cols])
        D_inf = np.max(np.abs(Z[:, None, :] - Z[None, :, :]), axis=2)
        fsep, h20, shots = g["f_sep_GW"].values, g["H20"].values, g["SHOT"].values
        ii, jj = np.where(np.triu(D_inf <= 0.12, k=1))
        ds = shots[ii] != shots[jj]
        ii, jj = ii[ds], jj[ds]
        sw = fsep[ii] > fsep[jj]
        i0, j0 = np.where(sw, jj, ii), np.where(sw, ii, jj)
        df_ = np.log(fsep[j0] / fsep[i0])
        kp = df_ >= 0.25
        i0, j0, df_ = i0[kp], j0[kp], df_[kp]
        dh_ = np.log(h20[j0] / h20[i0])
        lm, hm = fsep[j0] < 0.10, fsep[i0] >= 0.10

        inv_sh = np.unique(np.concatenate([shots[i0], shots[j0]]))
        jk_all, jk_diff = [], []
        for s in inv_sh:
            ks = (shots[i0] != s) & (shots[j0] != s)
            jk_all.append(float(np.sum(df_[ks] * dh_[ks]) / np.sum(df_[ks]**2)))
            kl, kh = ks & lm, ks & hm
            if kl.sum() > 0 and kh.sum() > 0:
                jk_diff.append(float(np.sum(df_[kh] * dh_[kh]) / np.sum(df_[kh]**2) - np.sum(df_[kl] * dh_[kl]) / np.sum(df_[kl]**2)))
        jk_all = np.array(jk_all)
        jk_diff = np.array(jk_diff)
        se_jk_all = float(np.sqrt((len(jk_all) - 1.0) / len(jk_all) * np.sum((jk_all - jk_all.mean())**2)))
        se_jk_diff = float(np.sqrt((len(jk_diff) - 1.0) / len(jk_diff) * np.sum((jk_diff - jk_diff.mean())**2)))
        slp_all = float(np.sum(df_ * dh_) / np.sum(df_**2))
        slp_diff = float(np.sum(df_[hm] * dh_[hm]) / np.sum(df_[hm]**2) - np.sum(df_[lm] * dh_[lm]) / np.sum(df_[lm]**2))

        # Greedy disjoint 1-to-1 shot pairs sorted by smallest covariate distance D_inf
        order = np.argsort(D_inf[i0, j0])
        used_sh = set()
        d_idx = []
        for idx in order:
            sa_, sb_ = shots[i0[idx]], shots[j0[idx]]
            if sa_ not in used_sh and sb_ not in used_sh:
                used_sh.add(sa_)
                used_sh.add(sb_)
                d_idx.append(idx)
        d_idx = np.array(d_idx, dtype=np.int64)
        df_d, dh_d = df_[d_idx], dh_[d_idx]
        lm_d, hm_d = lm[d_idx], hm[d_idx]

        def _ols0(x, y):
            if len(x) < 3:
                return None, None
            b_ = float(np.sum(x * y) / np.sum(x**2))
            se_ = float(np.sqrt(np.sum((y - b_ * x)**2) / (len(x) - 1.0) / np.sum(x**2)))
            return b_, se_

        b_da, se_da = _ols0(df_d, dh_d)
        b_dl, se_dl = _ols0(df_d[lm_d], dh_d[lm_d])
        b_dh, se_dh = _ols0(df_d[hm_d], dh_d[hm_d])
        diff_d = float(b_dh - b_dl) if (b_dh is not None and b_dl is not None) else None
        se_diff_d = float(np.sqrt(se_dh**2 + se_dl**2)) if (se_dh is not None and se_dl is not None) else None
        # Bias-corrected matched-pair slopes (controlling directly for all 7 residual dln X_j)
        dZ = Z[j0] - Z[i0]
        def _bc(m_=None):
            if m_ is None:
                return float(np.linalg.lstsq(np.column_stack([df_, dZ]), dh_, rcond=None)[0][0])
            if m_.sum() < 12:
                return None
            return float(np.linalg.lstsq(np.column_stack([df_[m_], dZ[m_]]), dh_[m_], rcond=None)[0][0])
        bc_all, bc_lo, bc_hi = _bc(), _bc(lm), _bc(hm)

        # Separation-cutoff sensitivity (errors-in-variables attenuation check across dln f >= 0.15..0.60)
        df_full = np.log(fsep[np.where(sw, ii, jj)] / fsep[np.where(sw, jj, ii)])
        dh_full = np.log(h20[np.where(sw, ii, jj)] / h20[np.where(sw, jj, ii)])
        sep_sens = {}
        for thr in [0.15, 0.25, 0.40, 0.60]:
            k_t = df_full >= thr
            if k_t.sum() >= 10:
                sep_sens[f"ge_{thr:.2f}"] = {"N": int(k_t.sum()), "slope": float(np.sum(df_full[k_t] * dh_full[k_t]) / np.sum(df_full[k_t]**2))}

        disj_and_jk[tok] = {
            "loso_jackknife_all_slope": slp_all,
            "loso_jackknife_all_se": se_jk_all,
            "loso_jackknife_high_minus_low": slp_diff,
            "loso_jackknife_high_minus_low_se": se_jk_diff,
            "loso_jackknife_high_minus_low_t": float(slp_diff / se_jk_diff),
            "loso_high_minus_low_min_max": [float(jk_diff.min()), float(jk_diff.max())],
            "disjoint_1to1_N_pairs": int(len(d_idx)),
            "disjoint_1to1_all_slope": b_da,
            "disjoint_1to1_all_se": se_da,
            "disjoint_1to1_N_low": int(lm_d.sum()),
            "disjoint_1to1_low_slope": b_dl,
            "disjoint_1to1_low_se": se_dl,
            "disjoint_1to1_N_high": int(hm_d.sum()),
            "disjoint_1to1_high_slope": b_dh,
            "disjoint_1to1_high_se": se_dh,
            "disjoint_1to1_high_minus_low": diff_d,
            "disjoint_1to1_high_minus_low_se": se_diff_d,
            "disjoint_1to1_high_minus_low_t": float(diff_d / se_diff_d) if (diff_d is not None and se_diff_d) else None,
            "bias_corrected_all": bc_all,
            "bias_corrected_low": bc_lo,
            "bias_corrected_high": bc_hi,
            "bias_corrected_high_minus_low": float(bc_hi - bc_lo) if (bc_hi is not None and bc_lo is not None) else None,
            "separation_cutoff_sensitivity": sep_sens,
        }
    out["within_device_jackknife_and_disjoint"] = disj_and_jk

    # Independent baseline (H98 from 1998 & raw TAUTH with zero scaling law) + Mahalanobis matching invariance check
    base_mah_inv = {}
    for idx_t, tok in enumerate(["AUG", "AUGW", "JETILW"]):
        g = mil[(mil["TOK"] == tok) & mil["f_sep_GW"].notna()].reset_index(drop=True)
        Z = np.column_stack([np.log(np.abs(g[c].values)) for c in match_cols])
        D_inf = np.max(np.abs(Z[:, None, :] - Z[None, :, :]), axis=2)
        fsep, shots = g["f_sep_GW"].values, g["SHOT"].values

        def _boot_target(i0_, j0_, y_arr, seed_v):
            df_t = np.log(fsep[j0_] / fsep[i0_])
            dh_t = np.log(y_arr[j0_] / y_arr[i0_])
            lm_t, hm_t = fsep[j0_] < 0.10, fsep[i0_] >= 0.10
            sa_ = float(np.sum(df_t * dh_t) / np.sum(df_t**2))
            sl_ = float(np.sum(df_t[lm_t] * dh_t[lm_t]) / np.sum(df_t[lm_t]**2))
            sh_ = float(np.sum(df_t[hm_t] * dh_t[hm_t]) / np.sum(df_t[hm_t]**2))
            ush_ = np.unique(shots)
            sm_ = {s: k for k, s in enumerate(ush_)}
            si_, sj_ = np.array([sm_[s] for s in shots[i0_]]), np.array([sm_[s] for s in shots[j0_]])
            rng_m = np.random.default_rng(seed_v)
            ba_, bd_ = [], []
            for _ in range(1000):
                cnt = np.bincount(rng_m.integers(0, len(ush_), size=len(ush_)), minlength=len(ush_))
                wd = cnt[si_] * cnt[sj_]
                da = float(np.sum(wd * df_t**2))
                if da > 0:
                    ba_.append(float(np.sum(wd * df_t * dh_t) / da))
                dl, dh = float(np.sum(wd[lm_t] * df_t[lm_t]**2)), float(np.sum(wd[hm_t] * df_t[hm_t]**2))
                if dl > 0 and dh > 0:
                    bd_.append(float(np.sum(wd[hm_t] * df_t[hm_t] * dh_t[hm_t]) / dh - np.sum(wd[lm_t] * df_t[lm_t] * dh_t[lm_t]) / dl))
            return {
                "N_pairs": int(len(i0_)),
                "all": sa_, "all_ci95": [float(np.percentile(ba_, 2.5)), float(np.percentile(ba_, 97.5))],
                "low": sl_, "high": sh_, "high_minus_low": float(sh_ - sl_),
                "high_minus_low_ci95": [float(np.percentile(bd_, 2.5)), float(np.percentile(bd_, 97.5))],
            }

        ii, jj = np.where(np.triu(D_inf <= 0.12, k=1))
        ds = shots[ii] != shots[jj]
        ii, jj = ii[ds], jj[ds]
        sw = fsep[ii] > fsep[jj]
        i0, j0 = np.where(sw, jj, ii), np.where(sw, ii, jj)
        kp = np.log(fsep[j0] / fsep[i0]) >= 0.25
        i0, j0 = i0[kp], j0[kp]

        sd_z = np.std(Z, axis=0)
        use_c = sd_z > 1e-4
        Zs = (Z[:, use_c] - Z[:, use_c].mean(0)) / sd_z[use_c]
        cov_inv = np.linalg.pinv(np.cov(Zs, rowvar=False))
        diff_z = Zs[:, None, :] - Zs[None, :, :]
        D_mah = np.sqrt(np.einsum("ijk,kl,ijl->ij", diff_z, cov_inv, diff_z))
        ii2, jj2 = np.where(np.triu(D_mah <= 1.0, k=1))
        ds2 = shots[ii2] != shots[jj2]
        ii2, jj2 = ii2[ds2], jj2[ds2]
        sw2 = fsep[ii2] > fsep[jj2]
        i2, j2 = np.where(sw2, jj2, ii2), np.where(sw2, ii2, jj2)
        kp2 = np.log(fsep[j2] / fsep[i2]) >= 0.25
        i2, j2 = i2[kp2], j2[kp2]

        base_mah_inv[tok] = {
            "L_inf_H98": _boot_target(i0, j0, g["H98"].values, 810 + idx_t),
            "L_inf_raw_TAUTH": _boot_target(i0, j0, g["TAUTH"].values, 820 + idx_t),
            "Mahalanobis_1p0_H20": _boot_target(i2, j2, g["H20"].values, 830 + idx_t),
        }
    out["within_device_baseline_and_metric_invariance"] = base_mah_inv

    # Strictly 1-observation-per-shot (shot-median collapsed) matched pairs (eliminating multi-time-slice multiplicity)
    out["within_device_shot_collapsed"] = {}
    num_sc = match_cols + ["f_sep_GW", "H20", "H98", "TAUTH", "nesep_nel", "f_GW"]
    for idx_t, tok in enumerate(["AUG", "AUGW", "JETILW"]):
        g_sc = mil[(mil["TOK"] == tok) & mil["f_sep_GW"].notna()].groupby("SHOT", as_index=False)[num_sc].median()
        out["within_device_shot_collapsed"][tok] = _eval_within_pairs(g_sc, tol=0.12, var_col="f_sep_GW", fc=0.10, n_boot=1000, seed_val=901 + idx_t)
        out["within_device_shot_collapsed"][tok]["N_unique_shots"] = int(len(g_sc))

    # Strictly TYPE-I ELM within-device matched pairs (excluding TYPE-II small-ELM discharges)
    out["within_device_typeI_only"] = {}
    for idx_t, tok in enumerate(["AUG", "AUGW", "JETILW"]):
        g_t1 = mil[(mil["TOK"] == tok) & mil["f_sep_GW"].notna() & (mil["ELMTYPE"] == "TYPE-I")].reset_index(drop=True)
        out["within_device_typeI_only"][tok] = _eval_within_pairs(g_t1, tol=0.12, var_col="f_sep_GW", fc=0.10, n_boot=2000, seed_val=601 + idx_t)
        out["within_device_typeI_only"][tok]["N_rows_typeI"] = int(len(g_t1))

    # Matched-pair confounder audit (PRAD/f_rad, Kotschenreuther tau_E,rad, PECRH, W_fast, ZEFF)
    conf_audit = {}
    for tok in ["AUG", "AUGW", "JETILW"]:
        g = mil[(mil["TOK"] == tok) & mil["f_sep_GW"].notna()].reset_index(drop=True)
        Z = np.column_stack([np.log(np.abs(g[c].values)) for c in match_cols])
        D_inf = np.max(np.abs(Z[:, None, :] - Z[None, :, :]), axis=2)
        fsep, h20, shots = g["f_sep_GW"].values, g["H20"].values, g["SHOT"].values
        ii, jj = np.where(np.triu(D_inf <= 0.12, k=1))
        ds = shots[ii] != shots[jj]
        ii, jj = ii[ds], jj[ds]
        sw = fsep[ii] > fsep[jj]
        i0, j0 = np.where(sw, jj, ii), np.where(sw, ii, jj)
        df_ = np.log(fsep[j0] / fsep[i0])
        kp = df_ >= 0.25
        i0, j0, df_ = i0[kp], j0[kp], df_[kp]
        dh_ = np.log(h20[j0] / h20[i0])
        entry_c = {"elmtype_counts": g["ELMTYPE"].value_counts(dropna=False).to_dict()}

        # Radiation fraction f_rad and radiation-subtracted tau_rad = W_th / (P_lth - P_rad)
        frad = g["f_rad"].values
        m_rad = np.isfinite(frad[i0]) & np.isfinite(frad[j0])
        if m_rad.sum() >= 20:
            dfr = frad[j0[m_rad]] - frad[i0[m_rad]]
            b_rad = np.linalg.lstsq(np.column_stack([df_[m_rad], dfr]), dh_[m_rad], rcond=None)[0]
            prad_MW = g["PRAD"].values / 1e6
            pnet = g["PLTH"].values - prad_MW
            m_pn = m_rad & (pnet[i0] > 0.2 * g["PLTH"].values[i0]) & (pnet[j0] > 0.2 * g["PLTH"].values[j0])
            tau_rad = g["TAUTH"].values * (g["PLTH"].values / np.where(pnet > 0, pnet, np.nan))
            entry_c["f_rad"] = {
                "N_pairs": int(m_rad.sum()),
                "unadj_slope": float(np.sum(df_[m_rad] * dh_[m_rad]) / np.sum(df_[m_rad]**2)),
                "ctrl_frad_slope": float(b_rad[0]),
                "d_frad_dlnf": float(np.sum(df_[m_rad] * dfr) / np.sum(df_[m_rad]**2)),
                "N_tau_rad_pairs": int(m_pn.sum()),
                "dln_tau_slope": float(np.sum(df_[m_pn] * np.log(g["TAUTH"].values[j0[m_pn]] / g["TAUTH"].values[i0[m_pn]])) / np.sum(df_[m_pn]**2)) if m_pn.sum() >= 20 else None,
                "dln_tau_rad_slope": float(np.sum(df_[m_pn] * np.log(tau_rad[j0[m_pn]] / tau_rad[i0[m_pn]])) / np.sum(df_[m_pn]**2)) if m_pn.sum() >= 20 else None,
            }
        # ECRH fraction
        pecrh = g["PECRH"].fillna(0.0).values / (g["PLTH"].values * 1e6)
        m_ec = g["PECRH"].notna().values
        m_ecp = m_ec[i0] & m_ec[j0]
        if m_ecp.sum() >= 20:
            dec = pecrh[j0[m_ecp]] - pecrh[i0[m_ecp]]
            if np.std(dec) > 1e-4:
                b_ec = np.linalg.lstsq(np.column_stack([df_[m_ecp], dec]), dh_[m_ecp], rcond=None)[0]
                entry_c["f_ecrh"] = {"N_pairs": int(m_ecp.sum()), "ctrl_fecrh_slope": float(b_ec[0]), "d_fecrh_dlnf": float(np.sum(df_[m_ecp] * dec) / np.sum(df_[m_ecp]**2))}
            else:
                entry_c["f_ecrh"] = {"N_pairs": int(m_ecp.sum()), "note": "PECRH~0"}
        # Fast-ion energy fraction W_fast / W_th
        wfast = np.where((g["WTOT"].notna()) & (g["WTH"].notna()) & (g["WTH"] > 0), (g["WTOT"] - g["WTH"]) / g["WTH"], np.nan)
        m_wf = np.isfinite(wfast[i0]) & np.isfinite(wfast[j0])
        if m_wf.sum() >= 20:
            dwf = wfast[j0[m_wf]] - wfast[i0[m_wf]]
            b_wf = np.linalg.lstsq(np.column_stack([df_[m_wf], dwf]), dh_[m_wf], rcond=None)[0]
            entry_c["w_fast"] = {"N_pairs": int(m_wf.sum()), "ctrl_wfast_slope": float(b_wf[0]), "d_wfast_dlnf": float(np.sum(df_[m_wf] * dwf) / np.sum(df_[m_wf]**2))}
        # Z_eff
        zeff = g["ZEFF"].values
        mz = np.isfinite(zeff[i0]) & np.isfinite(zeff[j0]) & (zeff[i0] > 0.5) & (zeff[j0] > 0.5)
        if mz.sum() >= 20:
            dz = zeff[j0[mz]] - zeff[i0[mz]]
            bz = np.linalg.lstsq(np.column_stack([df_[mz], dz]), dh_[mz], rcond=None)[0]
            entry_c["zeff"] = {
                "N_pairs": int(mz.sum()),
                "unadj_slope": float(np.sum(df_[mz] * dh_[mz]) / np.sum(df_[mz]**2)),
                "ctrl_zeff_slope": float(bz[0]),
                "d_zeff_dlnf": float(np.sum(df_[mz] * dz) / np.sum(df_[mz]**2)),
            }
        # Deep H-mode filter (P_lth / P_LH >= 1.5 using Martin 2008 L-H threshold scaling)
        R_g = g["RGEO"].values
        a_g = R_g * g["EPS"].values
        S_g = 4.0 * np.pi**2 * R_g * a_g * np.sqrt(0.5 * (1.0 + g["KAPPAA"].values**2))
        p_lh = 0.0488 * ((g["NEL"].values / 10.0)**0.717) * (g["BT"].abs().values**0.803) * (S_g**0.941) * (2.0 / g["MEFF"].values)
        p_ratio = g["PLTH"].values / p_lh
        m_deep = (0.5 * (p_ratio[i0] + p_ratio[j0])) >= 1.5
        lo_d = m_deep & (fsep[i0] < 0.10) & (fsep[j0] < 0.10)
        hi_d = m_deep & (fsep[i0] >= 0.10) & (fsep[j0] >= 0.10)
        entry_c["deep_hmode_PLH_ge1p5"] = {
            "N_pairs": int(m_deep.sum()),
            "all_slope": float(np.sum(df_[m_deep] * dh_[m_deep]) / np.sum(df_[m_deep]**2)) if m_deep.sum() >= 10 else None,
            "N_low": int(lo_d.sum()),
            "low_slope": float(np.sum(df_[lo_d] * dh_[lo_d]) / np.sum(df_[lo_d]**2)) if lo_d.sum() >= 10 else None,
            "N_high": int(hi_d.sum()),
            "high_slope": float(np.sum(df_[hi_d] * dh_[hi_d]) / np.sum(df_[hi_d]**2)) if hi_d.sum() >= 10 else None,
        }
        # Bulk Greenwald fraction split (testing density-limit independence inside matched pairs, cf. Kotschenreuther+2024)
        fgw_m = 0.5 * (g["f_GW"].values[i0] + g["f_GW"].values[j0])
        m_fgw_lo = fgw_m < 0.60
        m_fgw_hi = fgw_m >= 0.60
        entry_c["bulk_fGW_density_limit_split"] = {
            "N_fGW_lt_060": int(m_fgw_lo.sum()),
            "slope_fGW_lt_060": float(np.sum(df_[m_fgw_lo] * dh_[m_fgw_lo]) / np.sum(df_[m_fgw_lo]**2)) if m_fgw_lo.sum() >= 10 else None,
            "N_fGW_ge_060": int(m_fgw_hi.sum()),
            "slope_fGW_ge_060": float(np.sum(df_[m_fgw_hi] * dh_[m_fgw_hi]) / np.sum(df_[m_fgw_hi]**2)) if m_fgw_hi.sum() >= 10 else None,
        }
        conf_audit[tok] = entry_c
    out["matched_pair_confounder_audit"] = conf_audit

    # Within-the-same-shot (SHOT[i] == SHOT[j]) fixed-effects & same-shot matched-ramp test
    same_shot = {}
    for tok in ["AUG", "AUGW", "JETILW"]:
        g_ss = mil[(mil["TOK"] == tok) & mil["f_sep_GW"].notna()].copy().reset_index(drop=True)
        vc_s = g_ss["SHOT"].value_counts()
        ms = vc_s[vc_s >= 2].index
        gm = g_ss[g_ss["SHOT"].isin(ms)].copy().reset_index(drop=True)
        gm["lnH20"] = np.log(gm["H20"].values)
        gm["lnfsep"] = np.log(gm["f_sep_GW"].values)
        gm["lnTAUTH"] = np.log(gm["TAUTH"].values)
        for c_dm in ["lnH20", "lnfsep", "lnTAUTH"]:
            gm[c_dm + "_dm"] = gm[c_dm] - gm.groupby("SHOT")[c_dm].transform("mean")
        eng_dm = []
        for c_e in ["IP", "BT", "NEL", "PLTH", "DELTA1", "KAPPAA"]:
            ve = np.log(np.abs(gm[c_e].values))
            eng_dm.append(ve - pd.Series(ve).groupby(gm["SHOT"].values).transform("mean").values)
        x_dm, y_dm = gm["lnfsep_dm"].values, gm["lnH20_dm"].values
        b_fe = float(np.sum(x_dm * y_dm) / np.sum(x_dm**2))
        res_fe = y_dm - b_fe * x_dm
        u_ms = gm["SHOT"].unique()
        sc2 = sum(float(np.sum(x_dm[gm["SHOT"].values == s] * res_fe[gm["SHOT"].values == s]))**2 for s in u_ms)
        se_fe = float(np.sqrt((len(u_ms) / (len(u_ms) - 1.0)) * sc2) / np.sum(x_dm**2))
        b_fe_ctrl = np.linalg.lstsq(np.column_stack(eng_dm + [x_dm]), gm["lnTAUTH_dm"].values, rcond=None)[0]
        Z_ss = np.column_stack([np.log(np.abs(gm[c].values)) for c in match_cols])
        D_ss = np.max(np.abs(Z_ss[:, None, :] - Z_ss[None, :, :]), axis=2)
        fs_s, h_s, sh_s = gm["f_sep_GW"].values, gm["H20"].values, gm["SHOT"].values
        ii, jj = np.where(np.triu((D_ss <= 0.12) & (sh_s[:, None] == sh_s[None, :]), k=1))
        sw = fs_s[ii] > fs_s[jj]
        i0, j0 = np.where(sw, jj, ii), np.where(sw, ii, jj)
        df_s = np.log(fs_s[j0] / fs_s[i0]) if len(i0) else np.array([])
        kp_s = df_s >= 0.25 if len(i0) else np.array([], dtype=bool)
        i0, j0, df_s = i0[kp_s], j0[kp_s], df_s[kp_s]
        dh_s = np.log(h_s[j0] / h_s[i0]) if len(i0) else np.array([])
        same_shot[tok] = {
            "N_multislice_rows": int(len(gm)),
            "N_multislice_shots": int(len(u_ms)),
            "shot_FE_dlnH20_dlnfsep": b_fe,
            "shot_FE_se_cluster": se_fe,
            "shot_FE_ctrl6eng_gamma": float(b_fe_ctrl[-1]),
            "N_same_shot_matched_pairs": int(len(i0)),
            "N_same_shot_matched_shots": int(len(np.unique(sh_s[i0]))) if len(i0) else 0,
            "same_shot_matched_slope": float(np.sum(df_s * dh_s) / np.sum(df_s**2)) if len(i0) >= 3 else None,
        }
    out["within_same_shot_evolution"] = same_shot

    # Complete (TOK, WALMAT, DIVMAT) PFC campaign audit across all N=1,645 NESEP > 0 rows
    pfc_rows = []
    sub_pfc = mil[mil["f_sep_GW"].notna()]
    for (tk_p, wm_p, dm_p), gp in sub_pfc.groupby(["TOK", "WALMAT", "DIVMAT"], dropna=False):
        pfc_rows.append({
            "TOK": str(tk_p), "WALMAT": str(wm_p), "DIVMAT": str(dm_p),
            "N": int(len(gp)), "N_shots": int(gp["SHOT"].nunique()),
            "med_f_sep_GW": float(gp["f_sep_GW"].median()),
            "med_H20": float(gp["H20"].median()),
            "slope_fsepGW": float(np.polyfit(np.log(gp["f_sep_GW"]), np.log(gp["H20"]), 1)[0]) if len(gp) >= 5 else None,
            "r_fsepGW": float(np.corrcoef(np.log(gp["f_sep_GW"]), np.log(gp["H20"]))[0, 1]) if len(gp) >= 5 else None,
            "r_nsepN": float(np.corrcoef(np.log(gp["nesep_nel"]), np.log(gp["H20"]))[0, 1]) if len(gp) >= 5 else None,
        })
    out["pfc_campaign_breakdown"] = pfc_rows

    # AUG PFC sub-stratification (comparing all-C vs C-divertor vs mixed C-W, cf. Kotschenreuther+2024)
    g_aug = mil[(mil["TOK"] == "AUG") & mil["f_sep_GW"].notna()].copy()
    g_aug_allc = g_aug[(g_aug["WALMAT"] == "C") & (g_aug["DIVMAT"] == "C")]
    out["aug_pfc_substratified_pairs"] = {
        "AUG_WallC_DivC": _eval_within_pairs(g_aug_allc, tol=0.12, var_col="f_sep_GW", fc=0.10, n_boot=1000, seed_val=501),
        "AUG_WallC_DivC_nsepN": _eval_within_pairs(g_aug_allc, tol=0.12, var_col="nesep_nel", fc=0.18, n_boot=1000, seed_val=504),
        "AUG_DivC": _eval_within_pairs(g_aug[g_aug["DIVMAT"] == "C"], tol=0.12, var_col="f_sep_GW", fc=0.10, n_boot=1000, seed_val=502),
        "AUG_WallCW": _eval_within_pairs(g_aug[g_aug["WALMAT"] == "C-W"], tol=0.12, var_col="f_sep_GW", fc=0.10, n_boot=1000, seed_val=503),
    }

    # 2b. Cross-device difference-in-differences, power/MDE, f_sep,GW support quantiles, & AUG matched-pair hinge CI
    def _boot_did_draws(g_in, seed_d, n_boot_d=2000):
        g_in = g_in.reset_index(drop=True)
        Z_d = np.column_stack([np.log(np.abs(g_in[c].values)) for c in match_cols])
        D_d = np.max(np.abs(Z_d[:, None, :] - Z_d[None, :, :]), axis=2)
        fs_d, h_d, sh_d = g_in["f_sep_GW"].values, g_in["H20"].values, g_in["SHOT"].values
        ii, jj = np.where(np.triu(D_d <= 0.12, k=1))
        ds = sh_d[ii] != sh_d[jj]
        ii, jj = ii[ds], jj[ds]
        sw = fs_d[ii] > fs_d[jj]
        i0, j0 = np.where(sw, jj, ii), np.where(sw, ii, jj)
        df_d = np.log(fs_d[j0] / fs_d[i0])
        kp = df_d >= 0.25
        i0, j0, df_d = i0[kp], j0[kp], df_d[kp]
        dh_d = np.log(h_d[j0] / h_d[i0])
        lo = (fs_d[i0] < 0.10) & (fs_d[j0] < 0.10)
        hi = (fs_d[i0] >= 0.10) & (fs_d[j0] >= 0.10)
        m_lnf = 0.5 * (np.log(fs_d[i0]) + np.log(fs_d[j0])) - np.log(0.10)
        a11, a12, a22 = df_d**2, (df_d**2) * m_lnf, (df_d * m_lnf)**2
        y1, y2 = df_d * dh_d, df_d * m_lnf * dh_d
        s_hl = float(y1[hi].sum() / a11[hi].sum() - y1[lo].sum() / a11[lo].sum())
        s_b1 = float((a11.sum() * y2.sum() - a12.sum() * y1.sum()) / (a11.sum() * a22.sum() - a12.sum()**2))
        u_sh = np.unique(sh_d)
        imap = {s: k for k, s in enumerate(u_sh)}
        si = np.array([imap[s] for s in sh_d[i0]])
        sj = np.array([imap[s] for s in sh_d[j0]])
        rng_d = np.random.default_rng(seed_d)
        K_s = len(u_sh)
        hl_d = np.full(n_boot_d, np.nan)
        b1_d = np.full(n_boot_d, np.nan)
        for b in range(n_boot_d):
            c = np.bincount(rng_d.integers(0, K_s, size=K_s), minlength=K_s)
            w = c[si] * c[sj]
            if w[lo].sum() > 0 and w[hi].sum() > 0:
                hl_d[b] = np.sum(w[hi] * y1[hi]) / np.sum(w[hi] * a11[hi]) - np.sum(w[lo] * y1[lo]) / np.sum(w[lo] * a11[lo])
            S11, S12, S22 = np.sum(w * a11), np.sum(w * a12), np.sum(w * a22)
            det = S11 * S22 - S12 * S12
            if det > 1e-12:
                b1_d[b] = (S11 * np.sum(w * y2) - S12 * np.sum(w * y1)) / det
        return s_hl, hl_d, s_b1, b1_d

    did_draws = {}
    power_mde = {}
    for idx_d, (lbl_d, cond_d) in enumerate([
        ("AUG", (mil["TOK"] == "AUG") & mil["f_sep_GW"].notna()),
        ("AUG_allC", (mil["TOK"] == "AUG") & (mil["WALMAT"] == "C") & (mil["DIVMAT"] == "C") & mil["f_sep_GW"].notna()),
        ("AUG_TypeI", (mil["TOK"] == "AUG") & (mil["ELMTYPE"] == "TYPE-I") & mil["f_sep_GW"].notna()),
        ("AUGW", (mil["TOK"] == "AUGW") & mil["f_sep_GW"].notna()),
        ("AUGW_TypeI", (mil["TOK"] == "AUGW") & (mil["ELMTYPE"] == "TYPE-I") & mil["f_sep_GW"].notna()),
        ("JETILW", (mil["TOK"] == "JETILW") & mil["f_sep_GW"].notna()),
    ]):
        shl, hld, sb1, b1d = _boot_did_draws(mil[cond_d], 1001 + idx_d, 2000)
        did_draws[lbl_d] = (shl, hld, sb1, b1d)
        se_hl, se_b1 = float(np.nanstd(hld)), float(np.nanstd(b1d))
        power_mde[lbl_d] = {
            "hi_lo": shl, "se_hi_lo": se_hl, "mde80_hi_lo": float(2.80 * se_hl),
            "p_boot_hi_lo": float(2.0 * min(np.nanmean(hld >= 0), np.nanmean(hld <= 0))),
            "b1": sb1, "se_b1": se_b1, "mde80_b1": float(2.80 * se_b1),
            "p_boot_b1": float(2.0 * min(np.nanmean(b1d >= 0), np.nanmean(b1d <= 0))),
        }

    cross_did = {}
    for la, lb in [("AUG", "JETILW"), ("AUG", "AUGW"), ("AUG_allC", "JETILW"), ("AUG_allC", "AUGW"), ("AUG_TypeI", "AUGW_TypeI"), ("AUG_TypeI", "JETILW")]:
        d_hl = did_draws[la][1] - did_draws[lb][1]
        d_b1 = did_draws[la][3] - did_draws[lb][3]
        cross_did[f"{la}_minus_{lb}"] = {
            "diff_hi_lo": float(did_draws[la][0] - did_draws[lb][0]),
            "diff_hi_lo_ci95": [float(x) for x in np.nanpercentile(d_hl, [2.5, 97.5])],
            "diff_b1": float(did_draws[la][2] - did_draws[lb][2]),
            "diff_b1_ci95": [float(x) for x in np.nanpercentile(d_b1, [2.5, 97.5])],
        }

    fsep_quantiles = {}
    for lbl_q, cond_q in [
        ("AUG", (mil["TOK"] == "AUG") & mil["f_sep_GW"].notna()),
        ("AUG_allC", (mil["TOK"] == "AUG") & (mil["WALMAT"] == "C") & (mil["DIVMAT"] == "C") & mil["f_sep_GW"].notna()),
        ("AUGW", (mil["TOK"] == "AUGW") & mil["f_sep_GW"].notna()),
        ("JETILW", (mil["TOK"] == "JETILW") & mil["f_sep_GW"].notna()),
    ]:
        vq = mil.loc[cond_q, "f_sep_GW"].values
        fsep_quantiles[lbl_q] = {
            "N": int(len(vq)),
            "frac_lt_008": float(np.mean(vq < 0.08)),
            "frac_lt_010": float(np.mean(vq < 0.10)),
            "pct_5_10_25_50_75_90": [float(x) for x in np.percentile(vq, [5, 10, 25, 50, 75, 90])],
        }

    # AUG matched-pair hinge location f_c* bootstrap (B=500 dyadic shot resamples)
    ga_h = g_aug.reset_index(drop=True)
    Za_h = np.column_stack([np.log(np.abs(ga_h[c].values)) for c in match_cols])
    Da_h = np.max(np.abs(Za_h[:, None, :] - Za_h[None, :, :]), axis=2)
    fs_a, h20_a, sh_a = ga_h["f_sep_GW"].values, ga_h["H20"].values, ga_h["SHOT"].values
    ii, jj = np.where(np.triu(Da_h <= 0.12, k=1))
    ds = sh_a[ii] != sh_a[jj]
    ii, jj = ii[ds], jj[ds]
    sw = fs_a[ii] > fs_a[jj]
    i0, j0 = np.where(sw, jj, ii), np.where(sw, ii, jj)
    df_a = np.log(fs_a[j0] / fs_a[i0])
    kp = df_a >= 0.25
    i0, j0, df_a = i0[kp], j0[kp], df_a[kp]
    dh_a = np.log(h20_a[j0] / h20_a[i0])
    fl_a, fh_a = fs_a[i0], fs_a[j0]
    ml_a = 0.5 * (np.log(fl_a) + np.log(fh_a)) - np.log(0.10)
    sse_lin_a = float(np.sum((dh_a - (np.sum(df_a * dh_a) / np.sum(df_a**2)) * df_a)**2))
    Xq_a = np.column_stack([df_a, df_a * ml_a])
    bq_a = np.linalg.lstsq(Xq_a, dh_a, rcond=None)[0]
    sse_quad_a = float(np.sum((dh_a - Xq_a @ bq_a)**2))
    fc_grid = np.linspace(0.05, 0.18, 66)
    H_grid = np.array([np.maximum(0.0, np.log(fh_a / fc)) - np.maximum(0.0, np.log(fl_a / fc)) for fc in fc_grid])
    best_sse_a, fc_opt_a, bh_opt_a = 1e30, 0.10, (0.0, 0.0)
    for kg, fc in enumerate(fc_grid):
        Xh_ = np.column_stack([df_a, H_grid[kg]])
        bh_ = np.linalg.lstsq(Xh_, dh_a, rcond=None)[0]
        ss_ = float(np.sum((dh_a - Xh_ @ bh_)**2))
        if ss_ < best_sse_a:
            best_sse_a, fc_opt_a, bh_opt_a = ss_, float(fc), (float(bh_[0]), float(bh_[1]))
    u_sha = np.unique(sh_a)
    imapa = {s: k for k, s in enumerate(u_sha)}
    sia = np.array([imapa[s] for s in sh_a[i0]])
    sja = np.array([imapa[s] for s in sh_a[j0]])
    rng_h = np.random.default_rng(777)
    Ka = len(u_sha)
    fc_boots = []
    for _ in range(500):
        c = np.bincount(rng_h.integers(0, Ka, size=Ka), minlength=Ka)
        w = c[sia] * c[sja]
        if w.sum() == 0:
            continue
        w_df2 = np.sum(w * df_a**2)
        w_dfy = np.sum(w * df_a * dh_a)
        w_y2 = np.sum(w * dh_a**2)
        best_s, best_fc = 1e30, 0.10
        for kg, fc in enumerate(fc_grid):
            hk = H_grid[kg]
            s12 = np.sum(w * df_a * hk)
            s22 = np.sum(w * hk * hk)
            sy2 = np.sum(w * hk * dh_a)
            det = w_df2 * s22 - s12 * s12
            if det <= 1e-12:
                continue
            b1 = (s22 * w_dfy - s12 * sy2) / det
            b2 = (w_df2 * sy2 - s12 * w_dfy) / det
            sse_k = w_y2 - (b1 * w_dfy + b2 * sy2)
            if sse_k < best_s:
                best_s, best_fc = sse_k, float(fc)
        fc_boots.append(best_fc)

    out["cross_device_did_and_hinge"] = {
        "power_mde_80pct": power_mde,
        "cross_device_did": cross_did,
        "f_sep_GW_quantiles": fsep_quantiles,
        "aug_matched_hinge_bootstrap": {
            "N_pairs": int(len(i0)),
            "rmse_linear": float(np.sqrt(sse_lin_a / len(i0))),
            "rmse_quadratic": float(np.sqrt(sse_quad_a / len(i0))),
            "rmse_hinge_opt": float(np.sqrt(best_sse_a / len(i0))),
            "fc_opt": fc_opt_a,
            "slope_below_fc": bh_opt_a[0],
            "slope_above_fc": float(bh_opt_a[0] + bh_opt_a[1]),
            "fc_boot_med": float(np.median(fc_boots)),
            "fc_boot_ci95": [float(x) for x in np.percentile(fc_boots, [2.5, 97.5])],
        },
    }

    # 2h. Cutoff-free nonparametric 3-df natural cubic spline nonlinearity test
    #     (4 quantile knots at 5/35/65/95% -> 1 linear + 2 nonlinear basis terms; 2-df Wald test)
    def _ncs_nl_basis(xv, knots):
        t = np.asarray(knots, dtype=float)
        K_n = len(t)
        def _dk(x_in, tk, tK):
            return (np.maximum(x_in - tk, 0.0) ** 3 - np.maximum(x_in - tK, 0.0) ** 3) / (tK - tk)
        d_km1 = _dk(xv, t[K_n - 2], t[K_n - 1])
        return np.column_stack([_dk(xv, t[k], t[K_n - 1]) - d_km1 for k in range(K_n - 2)])

    sub_ncs = mil[mil["NESEP_19"].notna()].copy().reset_index(drop=True)
    is_t1_ncs = sub_ncs["ELMTYPE"].astype(str).str.strip().str.upper() == "TYPE-I"
    ncs_subsets = [
        ("AUG", sub_ncs[sub_ncs["TOK"] == "AUG"].reset_index(drop=True)),
        ("AUG_allC", sub_ncs[(sub_ncs["TOK"] == "AUG") & (sub_ncs["WALMAT"] == "C") & (sub_ncs["DIVMAT"] == "C")].reset_index(drop=True)),
        ("AUG_TypeI", sub_ncs[(sub_ncs["TOK"] == "AUG") & is_t1_ncs].reset_index(drop=True)),
        ("AUGW", sub_ncs[sub_ncs["TOK"] == "AUGW"].reset_index(drop=True)),
        ("AUGW_TypeI", sub_ncs[(sub_ncs["TOK"] == "AUGW") & is_t1_ncs].reset_index(drop=True)),
        ("JETILW", sub_ncs[sub_ncs["TOK"] == "JETILW"].reset_index(drop=True)),
    ]

    ncs_matched = {}
    for lbl_n, d_n in ncs_subsets:
        M_n = np.column_stack([np.log(np.abs(d_n[c].values.astype(float))) for c in match_cols])
        n_n = len(d_n)
        fsep_n = np.log(d_n["f_sep_GW"].values.astype(float))
        h20_n = np.log(d_n["H20"].values.astype(float))
        shots_n = d_n["SHOT"].values
        ii_n, jj_n = [], []
        for i_idx in range(n_n):
            max_d = np.max(np.abs(M_n[i_idx + 1:] - M_n[i_idx]), axis=1)
            ok = (max_d <= 0.12) & (shots_n[i_idx + 1:] != shots_n[i_idx]) & (np.abs(fsep_n[i_idx + 1:] - fsep_n[i_idx]) >= 0.25)
            js_n = np.where(ok)[0] + i_idx + 1
            for j_idx in js_n:
                if fsep_n[j_idx] > fsep_n[i_idx]:
                    ii_n.append(i_idx)
                    jj_n.append(j_idx)
                else:
                    ii_n.append(j_idx)
                    jj_n.append(i_idx)
        ii_n = np.array(ii_n, dtype=int)
        jj_n = np.array(jj_n, dtype=int)
        x_all_n = np.concatenate([fsep_n[ii_n], fsep_n[jj_n]])
        knots_n = np.quantile(x_all_n, [0.05, 0.35, 0.65, 0.95])
        nl_i = _ncs_nl_basis(fsep_n[ii_n], knots_n)
        nl_j = _ncs_nl_basis(fsep_n[jj_n], knots_n)
        X_pn = np.column_stack([fsep_n[jj_n] - fsep_n[ii_n], nl_j - nl_i])
        dy_pn = h20_n[jj_n] - h20_n[ii_n]
        b_pn = np.linalg.lstsq(X_pn, dy_pn, rcond=None)[0]
        q15_n, q85_n = np.quantile(x_all_n, [0.15, 0.85])
        def _eval_ncs_slopes(bv, kn=knots_n, q1=q15_n, q2=q85_n):
            eps_fd = 1e-4
            def _fv(xv):
                nlv = _ncs_nl_basis(np.array([xv]), kn)[0]
                return bv[0] * xv + bv[1] * nlv[0] + bv[2] * nlv[1]
            return float((_fv(q1 + eps_fd) - _fv(q1 - eps_fd)) / (2 * eps_fd)), float((_fv(q2 + eps_fd) - _fv(q2 - eps_fd)) / (2 * eps_fd))
        s15_0, s85_0 = _eval_ncs_slopes(b_pn)
        ushots_n = np.unique(np.concatenate([shots_n[ii_n], shots_n[jj_n]]))
        si_n = np.searchsorted(ushots_n, shots_n[ii_n])
        sj_n = np.searchsorted(ushots_n, shots_n[jj_n])
        rng_ncs = np.random.default_rng(2025)
        boot_nl, boot_ds = [], []
        n_us = len(ushots_n)
        p_unif = np.full(n_us, 1.0 / n_us)
        for _ in range(1000):
            mult = rng_ncs.multinomial(n_us, p_unif)
            pw = mult[si_n] * mult[sj_n]
            if np.sum(pw > 0) < 10:
                continue
            sw = np.sqrt(pw.astype(float))
            bb = np.linalg.lstsq(X_pn * sw[:, None], dy_pn * sw, rcond=None)[0]
            boot_nl.append(bb[1:])
            s15_b, s85_b = _eval_ncs_slopes(bb)
            boot_ds.append(s85_b - s15_b)
        boot_nl = np.asarray(boot_nl)
        V_nl = np.cov(boot_nl.T)
        W_ncs = float(b_pn[1:] @ np.linalg.solve(V_nl, b_pn[1:]))
        p_ncs = float(chi2.sf(W_ncs, df=2))
        ds_ci = np.quantile(boot_ds, [0.025, 0.975])
        ncs_matched[lbl_n] = {
            "N_pairs": int(len(ii_n)),
            "N_shots": int(n_us),
            "wald_chi2_2": W_ncs,
            "p_value": p_ncs,
            "q15_fsep": float(np.exp(q15_n)),
            "q85_fsep": float(np.exp(q85_n)),
            "slope_q15": s15_0,
            "slope_q85": s85_0,
            "slope_diff_q85_minus_q15": float(s85_0 - s15_0),
            "slope_diff_ci95": [float(ds_ci[0]), float(ds_ci[1])],
        }

    ncs_reg = {}
    within_cov_ncs = ["IP", "BT", "NEL", "PLTH", "DELTA1", "KAPPAA", "MEFF"]
    for xkey, xcol in [("ln_fsepGW", "f_sep_GW"), ("ln_n_sepN", "nesep_nel")]:
        ncs_reg[xkey] = {}
        for lbl_n, d_n in ncs_subsets:
            x_r = np.log(d_n[xcol].values.astype(float))
            y_r = np.log(d_n["TAUTH"].values.astype(float))
            knots_r = np.quantile(x_r, [0.05, 0.35, 0.65, 0.95])
            nl_r = _ncs_nl_basis(x_r, knots_r)
            X_cols_r = [np.ones(len(d_n))]
            for c_r in within_cov_ncs:
                v_r = np.log(np.abs(d_n[c_r].values.astype(float)))
                if np.std(v_r) > 1e-6:
                    X_cols_r.append(v_r)
            X_cols_r.extend([x_r, nl_r[:, 0], nl_r[:, 1]])
            X_r = np.column_stack(X_cols_r)
            XtX_inv_r = np.linalg.inv(X_r.T @ X_r)
            b_r = XtX_inv_r @ (X_r.T @ y_r)
            res_r = y_r - X_r @ b_r
            c_codes_r = pd.factorize(d_n["SHOT"].values)[0]
            G_r = int(c_codes_r.max() + 1)
            cs_r = np.zeros((G_r, X_r.shape[1]))
            np.add.at(cs_r, c_codes_r, X_r * res_r[:, None])
            dfc_r = (G_r / max(G_r - 1, 1)) * ((len(y_r) - 1) / max(len(y_r) - X_r.shape[1], 1))
            cov_r = dfc_r * (XtX_inv_r @ (cs_r.T @ cs_r) @ XtX_inv_r)
            idx_nl_r = [X_r.shape[1] - 2, X_r.shape[1] - 1]
            b_nl_r = b_r[idx_nl_r]
            V_nl_r = cov_r[np.ix_(idx_nl_r, idx_nl_r)]
            W_r = float(b_nl_r @ np.linalg.solve(V_nl_r, b_nl_r))
            p_r = float(chi2.sf(W_r, df=2))
            q15_r, q85_r = np.quantile(x_r, [0.15, 0.85])
            eps_fd = 1e-4
            def _fvr(xv, br=b_r, kn=knots_r):
                nlv = _ncs_nl_basis(np.array([xv]), kn)[0]
                return br[-3] * xv + br[-2] * nlv[0] + br[-1] * nlv[1]
            s15_r = float((_fvr(q15_r + eps_fd) - _fvr(q15_r - eps_fd)) / (2 * eps_fd))
            s85_r = float((_fvr(q85_r + eps_fd) - _fvr(q85_r - eps_fd)) / (2 * eps_fd))
            ncs_reg[xkey][lbl_n] = {
                "N": int(len(d_n)),
                "N_shots": G_r,
                "wald_chi2_2": W_r,
                "p_value": p_r,
                "q15": float(np.exp(q15_r)),
                "q85": float(np.exp(q85_r)),
                "slope_q15": s15_r,
                "slope_q85": s85_r,
            }

    out["natural_cubic_spline_nonlinearity"] = {
        "matched_pairs_ncs_3df": ncs_matched,
        "within_device_reg_ncs_3df": ncs_reg,
    }

    # 3. Regime stratification & piecewise hinge threshold fit on ALL NESEP > 0 (N=1645)
    sub = mil[mil["f_sep_GW"].notna()].copy()
    for tok in ["AUG", "AUGW", "JETILW"]:
        g = sub[sub["TOK"] == tok]
        med_nu = g["nu_star"].median()
        med_d = g["DELTA"].median()
        reg = {}
        for lbl, m in [
            ("all", np.ones(len(g), dtype=bool)),
            ("f_sep_GW<0.10", g["f_sep_GW"].values < 0.10),
            ("f_sep_GW>=0.10", g["f_sep_GW"].values >= 0.10),
            ("nesep_nel<0.18", g["nesep_nel"].values < 0.18),
            ("nesep_nel>=0.18", g["nesep_nel"].values >= 0.18),
            ("low_nu_star", g["nu_star"].values < med_nu),
            ("high_nu_star", g["nu_star"].values >= med_nu),
            ("low_delta", g["DELTA"].values < med_d),
            ("high_delta", g["DELTA"].values >= med_d),
        ]:
            gm = g[m]
            if len(gm) < 15:
                continue
            x = np.log(gm["f_sep_GW"].values)
            y = np.log(gm["H20"].values)
            s, ic = np.polyfit(x, y, 1)
            r = float(np.corrcoef(x, y)[0, 1])
            gp = gm[gm["ne_peak"].notna()]
            sp_pk = float(np.polyfit(np.log(gp["f_sep_GW"].values), np.log(gp["ne_peak"].values), 1)[0]) if len(gp) >= 20 else None
            reg[lbl] = {
                "N": int(len(gm)),
                "slope_fsepGW": float(s),
                "corr_r": r,
                "med_H20": float(gm["H20"].median()),
                "med_fsepGW": float(gm["f_sep_GW"].median()),
                "med_nu_star": float(gm["nu_star"].median()),
                "slope_peaking": sp_pk,
            }
        # Fit optimal piecewise hinge threshold f_c in [0.05, 0.20]: ln H20 = a + b * max(0, ln(f_sep_GW / f_c))
        xf = g["f_sep_GW"].values
        yf = np.log(g["H20"].values)
        def hinge_sse(fc):
            h = np.maximum(0.0, np.log(xf / fc))
            if np.std(h) < 1e-8:
                return 1e9
            X_ = np.column_stack([np.ones(len(h)), h])
            b_ = np.linalg.lstsq(X_, yf, rcond=None)[0]
            return float(np.sum((yf - X_ @ b_)**2))
        opt = minimize_scalar(hinge_sse, bounds=(0.04, 0.20), method="bounded")
        fc_opt = float(opt.x)
        h_opt = np.maximum(0.0, np.log(xf / fc_opt))
        b_h = np.linalg.lstsq(np.column_stack([np.ones(len(h_opt)), h_opt]), yf, rcond=None)[0]
        sse_lin = float(np.sum((yf - np.polyval(np.polyfit(np.log(xf), yf, 1), np.log(xf)))**2))
        reg["hinge_fit"] = {
            "f_c_opt": fc_opt,
            "slope_above_fc": float(b_h[1]),
            "baseline_H20_below_fc": float(np.exp(b_h[0])),
            "rmse_hinge": float(np.sqrt(opt.fun / len(yf))),
            "rmse_linear": float(np.sqrt(sse_lin / len(yf))),
        }
        out["regime_stratification"][tok] = reg

    # Separatrix-density slopes before and after adjustment for central-to-line-average density (NE0/NEL)
    # on N = 1,078 discharges (AUG=815, JETILW=237, AUGW=26) and matched pairs with valid NE0.
    # NOTE: Adjusting for n_e0/n_bar alone does NOT partition confinement degradation into edge/pedestal
    # vs core percentages because other core transport changes and confounding can contribute to the adjusted slope.
    sub_pk = sub[sub["ne_peak"].notna()].copy()

    def _ols_cluster_se(X_, y_, shots_):
        b_ = np.linalg.lstsq(X_, y_, rcond=None)[0]
        res_ = y_ - X_ @ b_
        XtX_inv_ = np.linalg.inv(X_.T @ X_)
        codes_ = pd.factorize(shots_)[0]
        G_ = int(codes_.max() + 1)
        cs_ = np.zeros((G_, X_.shape[1]))
        np.add.at(cs_, codes_, X_ * res_[:, None])
        dfc_ = (G_ / max(G_ - 1, 1)) * ((len(y_) - 1) / max(len(y_) - X_.shape[1], 1))
        cov_ = dfc_ * (XtX_inv_ @ (cs_.T @ cs_) @ XtX_inv_)
        return b_, np.sqrt(np.diag(cov_)), G_

    def _unmatched_ne0_nel_adj(df_, ind_arrays, seed_val, n_boot=2000):
        assert df_["SHOT"].nunique() == df_.groupby(["TOK", "SHOT"]).ngroups
        xf_ = np.log(df_["f_sep_GW"].values)
        xp_ = np.log(df_["ne_peak"].values)
        yh_ = np.log(df_["H20"].values)
        sh_ = df_["SHOT"].values
        X0_ = np.column_stack([np.ones(len(xf_))] + ind_arrays + [xf_])
        X1_ = np.column_stack([np.ones(len(xf_))] + ind_arrays + [xf_, xp_])
        ix_ = 1 + len(ind_arrays)
        b0_, se0_, G_ = _ols_cluster_se(X0_, yh_, sh_)
        b1_, se1_, _ = _ols_cluster_se(X1_, yh_, sh_)
        ba_, sea_, _ = _ols_cluster_se(X0_, xp_, sh_)

        uniq_sh_ = np.unique(sh_)
        sh_map_ = {s: idx for idx, s in enumerate(uniq_sh_)}
        sc_ = np.array([sh_map_[s] for s in sh_], dtype=np.int64)
        S_ = len(uniq_sh_)
        rng_ = np.random.default_rng(seed_val)
        a0_, a1_, ad_, aa_ = [], [], [], []
        for _ in range(n_boot):
            cnt_ = np.bincount(rng_.integers(0, S_, size=S_), minlength=S_).astype(float)
            sw_ = np.sqrt(cnt_[sc_])
            if np.sum(sw_ > 0) <= X1_.shape[1] + 1:
                continue
            X0w_ = X0_ * sw_[:, None]
            bb0_ = np.linalg.lstsq(X0w_, yh_ * sw_, rcond=None)[0]
            bb1_ = np.linalg.lstsq(X1_ * sw_[:, None], yh_ * sw_, rcond=None)[0]
            bba_ = np.linalg.lstsq(X0w_, xp_ * sw_, rcond=None)[0]
            a0_.append(float(bb0_[ix_]))
            a1_.append(float(bb1_[ix_]))
            ad_.append(float(bb1_[ix_] - bb0_[ix_]))
            aa_.append(float(bba_[ix_]))
        _ci_u = lambda arr: [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))] if len(arr) >= 20 else None
        return {
            "N": int(len(df_)),
            "N_shots": int(G_),
            "slope_before_ne0_nel_adj": float(b0_[ix_]),
            "se_cluster_before": float(se0_[ix_]),
            "ci95_boot_before": _ci_u(a0_),
            "slope_after_ne0_nel_adj": float(b1_[ix_]),
            "se_cluster_after": float(se1_[ix_]),
            "ci95_boot_after": _ci_u(a1_),
            "slope_change_after_minus_before": float(b1_[ix_] - b0_[ix_]),
            "ci95_boot_change": _ci_u(ad_),
            "ne0_nel_coeff_in_H20": float(b1_[ix_ + 1]),
            "se_cluster_ne0_nel_coeff": float(se1_[ix_ + 1]),
            "dln_ne0_nel_dln_fsepGW": float(ba_[ix_]),
            "se_cluster_dln_ne0_nel_dln_fsepGW": float(sea_[ix_]),
            "ci95_boot_dln_ne0_nel_dln_fsepGW": _ci_u(aa_),
            "n_boot": int(n_boot),
        }

    is_w_pk = (sub_pk["TOK"] != "AUG").astype(float).values
    is_augw_pk = (sub_pk["TOK"] == "AUGW").astype(float).values
    is_jet_pk = (sub_pk["TOK"] == "JETILW").astype(float).values
    unmatched_pooled_wall = _unmatched_ne0_nel_adj(sub_pk, [is_w_pk], seed_val=801, n_boot=2000)
    unmatched_pooled_dev = _unmatched_ne0_nel_adj(sub_pk, [is_augw_pk, is_jet_pk], seed_val=804, n_boot=2000)

    unmatched_by_dev = {}
    for tk, sv in [("AUG", 802), ("JETILW", 803), ("AUGW", 805)]:
        gt = sub_pk[sub_pk["TOK"] == tk]
        unmatched_by_dev[tk] = _unmatched_ne0_nel_adj(gt, [], seed_val=sv, n_boot=2000)

    # Matched-pair slopes before and after adjusting for dln(NE0/NEL) (pairs where both discharges have valid NE0)
    # Using the exact same RNG seeds as within_device_nesep (AUG=123, AUGW=124, JETILW=125) with B=2,000 dyadic bootstrap,
    # plus same-PFC-campaign AUG (seed=126) and pure all-C AUG (seed=127) checks for campaign-mixing confounding.
    def _matched_ne0_nel_adj(gt_, sv_, same_campaign=False):
        gt_ = gt_.reset_index(drop=True)
        Zt = np.column_stack([np.log(np.abs(gt_[c].values)) for c in match_cols])
        D_inf = np.max(np.abs(Zt[:, None, :] - Zt[None, :, :]), axis=2)
        fsep_t, h20_t, pk_t, sh_t = gt_["f_sep_GW"].values, gt_["H20"].values, gt_["ne_peak"].values, gt_["SHOT"].values
        ii, jj = np.where(np.triu(D_inf <= 0.12, k=1))
        ds = sh_t[ii] != sh_t[jj]
        if same_campaign:
            camp_t = (gt_["WALMAT"].astype(str) + "/" + gt_["DIVMAT"].astype(str)).values
            ds &= (camp_t[ii] == camp_t[jj])
        ii, jj = ii[ds], jj[ds]
        sw = fsep_t[ii] > fsep_t[jj]
        i0, j0 = np.where(sw, jj, ii), np.where(sw, ii, jj)
        df_ = np.log(fsep_t[j0] / fsep_t[i0])
        kp = df_ >= 0.25
        i0, j0, df_ = i0[kp], j0[kp], df_[kp]
        dh_ = np.log(h20_t[j0] / h20_t[i0])
        dp_ = np.log(pk_t[j0] / pk_t[i0])
        dZ_ = Zt[j0] - Zt[i0]
        b_bef_m = float(np.sum(df_ * dh_) / np.sum(df_**2))
        b_aft_m = np.linalg.lstsq(np.column_stack([df_, dp_]), dh_, rcond=None)[0]
        b_pk_m = float(np.sum(df_ * dp_) / np.sum(df_**2))
        bc_bef_m = float(np.linalg.lstsq(np.column_stack([df_, dZ_]), dh_, rcond=None)[0][0])
        bc_aft_m = float(np.linalg.lstsq(np.column_stack([df_, dp_, dZ_]), dh_, rcond=None)[0][0])

        uniq_sh_ = np.unique(sh_t)
        sh_map_ = {s: idx for idx, s in enumerate(uniq_sh_)}
        si_ = np.array([sh_map_[s] for s in sh_t[i0]], dtype=np.int64)
        sj_ = np.array([sh_map_[s] for s in sh_t[j0]], dtype=np.int64)
        S_ = len(uniq_sh_)
        rng_m = np.random.default_rng(sv_)
        f2_ = df_ * df_
        fh_ = df_ * dh_
        fp_ = df_ * dp_
        p2_ = dp_ * dp_
        ph_ = dp_ * dh_
        bt_arr_, ba_arr_, bp_arr_, bpk_arr_, bdiff_arr_ = [], [], [], [], []
        for _ in range(2000):
            cnt_ = np.bincount(rng_m.integers(0, S_, size=S_), minlength=S_).astype(float)
            w_ = cnt_[si_] * cnt_[sj_]
            sf2_ = float(np.sum(w_ * f2_))
            if sf2_ <= 0.0:
                continue
            sfh_ = float(np.sum(w_ * fh_))
            bt_b = sfh_ / sf2_
            bt_arr_.append(bt_b)
            sfp_ = float(np.sum(w_ * fp_))
            sp2_ = float(np.sum(w_ * p2_))
            det_ = sf2_ * sp2_ - sfp_ * sfp_
            if det_ > 1e-12 * sf2_ * sp2_ and sp2_ > 0.0:
                sph_ = float(np.sum(w_ * ph_))
                ba_b = (sp2_ * sfh_ - sfp_ * sph_) / det_
                bp_b = (sf2_ * sph_ - sfp_ * sfh_) / det_
                ba_arr_.append(ba_b)
                bp_arr_.append(bp_b)
                bpk_arr_.append(sfp_ / sf2_)
                bdiff_arr_.append(ba_b - bt_b)
        _ci_m = lambda arr: [float(np.percentile(arr, 2.5)), float(np.percentile(arr, 97.5))] if len(arr) >= 20 else None
        return {
            "N_pairs_with_NE0": int(len(i0)),
            "N_shots_involved": int(len(np.unique(np.concatenate([sh_t[i0], sh_t[j0]])))),
            "slope_before_ne0_nel_adj": b_bef_m,
            "ci95_before": _ci_m(bt_arr_),
            "slope_after_ne0_nel_adj": float(b_aft_m[0]),
            "ci95_after": _ci_m(ba_arr_),
            "slope_change_after_minus_before": float(b_aft_m[0] - b_bef_m),
            "ci95_change": _ci_m(bdiff_arr_),
            "ne0_nel_coeff_in_H20": float(b_aft_m[1]),
            "ci95_ne0_nel_coeff": _ci_m(bp_arr_),
            "dln_ne0_nel_dln_fsepGW": b_pk_m,
            "ci95_dln_ne0_nel_dln_fsepGW": _ci_m(bpk_arr_),
            "bias_corrected_before": bc_bef_m,
            "bias_corrected_after": bc_aft_m,
            "n_boot": 2000,
        }

    matched_adj = {}
    for tk, sv in [("AUG", 123), ("JETILW", 125), ("AUGW", 124)]:
        matched_adj[tk] = _matched_ne0_nel_adj(sub_pk[sub_pk["TOK"] == tk], sv, same_campaign=False)
    aug_pk_df = sub_pk[sub_pk["TOK"] == "AUG"]
    matched_adj["AUG_same_campaign"] = _matched_ne0_nel_adj(aug_pk_df, 126, same_campaign=True)
    matched_adj["AUG_allC"] = _matched_ne0_nel_adj(
        aug_pk_df[(aug_pk_df["WALMAT"] == "C") & (aug_pk_df["DIVMAT"] == "C")], 127, same_campaign=False
    )

    out["ne0_nel_adjustment"] = {
        "N": int(len(sub_pk)),
        "N_shots": int(sub_pk["SHOT"].nunique()),
        "tok_counts": sub_pk["TOK"].value_counts().to_dict(),
        "unmatched_pooled_wall_ind": unmatched_pooled_wall,
        "unmatched_pooled_device_ind": unmatched_pooled_dev,
        "unmatched_by_device": unmatched_by_dev,
        "matched_pairs_with_NE0": matched_adj,
    }

    # 4. Direct comparison metrics for Kotschenreuther et al. (arXiv:2406.15693):
    #    n_sepN = n_e,sep / n_bar, n_sepN0 = n_e,sep / n_e(0), global alpha = eps * beta_pol
    R_s = sub["RGEO"].values
    a_s = R_s * sub["EPS"].values
    V_s = 2.0 * np.pi**2 * R_s * (a_s**2) * sub["KAPPAA"].values
    p_avg_s = (2.0 / 3.0) * (sub["PLTH"].values * sub["TAUTH"].values * 1e6) / V_s
    mu0 = 4.0e-7 * np.pi
    sub["alpha_K"] = sub["EPS"].values * (2.0 * mu0 * p_avg_s / (sub["B_pol"].values**2))
    sub["alpha_mhd"] = np.where(sub["BEPMHD"].notna() & (sub["BEPMHD"] > 0), sub["EPS"].values * sub["BEPMHD"].values, np.nan)
    sub["n_sepN0"] = np.where(sub["ne_peak"].notna(), sub["NESEP_19"] / (sub["NE0"] / 1e19), np.nan)

    def _lin_r2(df_, cols):
        X_ = np.column_stack([np.ones(len(df_))] + [df_[c].values for c in cols])
        y_ = df_["H20"].values
        b_ = np.linalg.lstsq(X_, y_, rcond=None)[0]
        return float(1.0 - np.sum((y_ - X_ @ b_)**2) / np.sum((y_ - y_.mean())**2))

    kot_comp = {}
    for lbl, g in [
        ("AUG", sub[sub["TOK"] == "AUG"]),
        ("AUG_WallC_DivC", sub[(sub["TOK"] == "AUG") & (sub["WALMAT"] == "C") & (sub["DIVMAT"] == "C")]),
        ("AUGW", sub[sub["TOK"] == "AUGW"]),
        ("JETILW", sub[sub["TOK"] == "JETILW"]),
    ]:
        gp = g[g["n_sepN0"].notna()]
        gm = gp[gp["alpha_mhd"].notna()]
        kot_comp[lbl] = {
            "N": int(len(g)),
            "N_with_NE0": int(len(gp)),
            "corr_lnH20_ln_fsepGW": float(np.corrcoef(np.log(g["f_sep_GW"]), np.log(g["H20"]))[0, 1]),
            "corr_lnH20_ln_nsepN": float(np.corrcoef(np.log(g["nesep_nel"]), np.log(g["H20"]))[0, 1]),
            "corr_lnH20_ln_nsepN0": float(np.corrcoef(np.log(gp["n_sepN0"]), np.log(gp["H20"]))[0, 1]) if len(gp) >= 15 else None,
            "lin_R2_H20_on_nsepN": _lin_r2(g, ["nesep_nel"]),
            "lin_R2_H20_on_alpha_and_nsepN": _lin_r2(g, ["alpha_K", "nesep_nel"]),
            "lin_R2_H20_on_alpha_and_nsepN0": _lin_r2(gp, ["alpha_K", "n_sepN0"]) if len(gp) >= 15 else None,
            "lin_R2_H20_on_alphaMHD_and_nsepN0": _lin_r2(gm, ["alpha_mhd", "n_sepN0"]) if len(gm) >= 15 else None,
        }
    out["kotschenreuther_comparison"] = kot_comp
    return out


def size_identifiability_audit(mil):
    """
    Explicit identifiability audit for alpha_R on two-machine subsets (NESEP > 0 and FUELRATE > 0)
    and tokamak-composition audit for exogenous f_GW splits on STD5-IL.
    """
    sub = mil[mil["NESEP_19"].notna()].copy().reset_index(drop=True)
    rgeo_stats_nesep = {}
    for tok, g in sub.groupby("TOK"):
        vals = g["RGEO"].values
        rgeo_stats_nesep[tok] = {
            "N": int(len(vals)),
            "mean": float(np.mean(vals)),
            "std": float(np.std(vals, ddof=1)),
            "cv_pct": float(100.0 * np.std(vals, ddof=1) / np.mean(vals)),
            "min": float(np.min(vals)),
            "max": float(np.max(vals)),
        }

    is_augw = (sub["TOK"] == "AUGW").astype(float).values
    is_jet = (sub["TOK"] == "JETILW").astype(float).values
    is_w = (sub["TOK"] != "AUG").astype(float).values
    ln_nesep = np.log(sub["NESEP_19"].values)
    ln_fsep = np.log(sub["f_sep_GW"].values)

    def _pack_fit(r, extra_keys=()):
        d = {
            "N": r["N"], "N_shots": r["N_shots"], "rmse": r["rmse"], "r2": r["r2"],
            "alpha_R": r["beta"]["RGEO"], "se_cluster_R": r["se_cluster"]["RGEO"], "se_wls_R": r["se_wls"]["RGEO"],
            "alpha_I": r["beta"]["IP"], "se_cluster_I": r["se_cluster"]["IP"],
            "alpha_B": r["beta"]["BT"], "se_cluster_B": r["se_cluster"]["BT"],
            "alpha_n": r["beta"]["NEL"], "se_cluster_n": r["se_cluster"]["NEL"],
            "alpha_P": r["beta"]["PLTH"], "se_cluster_P": r["se_cluster"]["PLTH"],
        }
        for k in extra_keys:
            d[f"gamma_{k}"] = r["beta"][k]
            d[f"se_cluster_{k}"] = r["se_cluster"][k]
        return d

    specs = [
        ("base_no_indicators", None),
        ("base_plus_lnNESEP", {"ln_NESEP": ln_nesep}),
        ("base_plus_lnfsepGW", {"ln_fsepGW": ln_fsep}),
        ("AUGW_JETILW_indicators", {"is_AUGW": is_augw, "is_JETILW": is_jet}),
        ("AUGW_JETILW_plus_lnNESEP", {"is_AUGW": is_augw, "is_JETILW": is_jet, "ln_NESEP": ln_nesep}),
        ("AUGW_JETILW_plus_lnfsepGW", {"is_AUGW": is_augw, "is_JETILW": is_jet, "ln_fsepGW": ln_fsep}),
        ("JETILW_only_indicator", {"is_JETILW": is_jet}),
        ("JETILW_only_plus_lnNESEP", {"is_JETILW": is_jet, "ln_NESEP": ln_nesep}),
        ("JETILW_only_plus_lnfsepGW", {"is_JETILW": is_jet, "ln_fsepGW": ln_fsep}),
        ("is_W_wall_indicator", {"is_W_wall": is_w}),
        ("is_W_wall_plus_lnNESEP", {"is_W_wall": is_w, "ln_NESEP": ln_nesep}),
        ("is_W_wall_plus_lnfsepGW", {"is_W_wall": is_w, "ln_fsepGW": ln_fsep}),
    ]
    nesep_ind_wls = {}
    nesep_ind_ols = {}
    for nm, ex in specs:
        ex_keys = tuple(ex.keys()) if ex else ()
        nesep_ind_wls[nm] = _pack_fit(wls_fit(sub, ENG_COLS, ex, "verdoolaege"), ex_keys)
        nesep_ind_ols[nm] = _pack_fit(wls_fit(sub, ENG_COLS, ex, "ols"), ex_keys)

    # Shot-clustered bootstrap CIs for device-indicator refits
    boot_ind = {
        "AUGW_JETILW_indicators": shot_cluster_bootstrap_wls(sub, {"is_AUGW": is_augw, "is_JETILW": is_jet}, n_boot=1000, seed=61),
        "AUGW_JETILW_plus_lnNESEP": shot_cluster_bootstrap_wls(sub, {"is_AUGW": is_augw, "is_JETILW": is_jet, "ln_NESEP": ln_nesep}, n_boot=1000, seed=62),
        "AUGW_JETILW_plus_lnfsepGW": shot_cluster_bootstrap_wls(sub, {"is_AUGW": is_augw, "is_JETILW": is_jet, "ln_fsepGW": ln_fsep}, n_boot=1000, seed=65),
        "JETILW_only_indicator": shot_cluster_bootstrap_wls(sub, {"is_JETILW": is_jet}, n_boot=1000, seed=63),
        "JETILW_only_plus_lnNESEP": shot_cluster_bootstrap_wls(sub, {"is_JETILW": is_jet, "ln_NESEP": ln_nesep}, n_boot=1000, seed=64),
    }

    # Single-device regressions (confirming gamma_NESEP < 0 and alpha_n shift within each machine separately)
    single_dev = {}
    cols_in = ["IP", "BT", "NEL", "PLTH", "DELTA1", "KAPPAA"]
    for tok in ["AUG", "AUGW", "JETILW"]:
        gt = sub[sub["TOK"] == tok]
        r0 = wls_fit(gt, cols_in, None, "ols")
        r1 = wls_fit(gt, cols_in, {"ln_NESEP": np.log(gt["NESEP_19"].values)}, "ols")
        single_dev[tok] = {
            "N": r0["N"], "N_shots": r0["N_shots"],
            "alpha_n_short": r0["beta"]["NEL"], "alpha_n_ext": r1["beta"]["NEL"],
            "alpha_I_short": r0["beta"]["IP"], "alpha_I_ext": r1["beta"]["IP"],
            "gamma_NESEP": r1["beta"]["ln_NESEP"], "se_cluster_NESEP": r1["se_cluster"]["ln_NESEP"],
            "rmse_short": r0["rmse"], "rmse_ext": r1["rmse"],
        }

    # FUELRATE > 0 (N=2,857) device-indicator audit (still only 2 major-radius clusters: AUG/AUGW vs JET/JETILW)
    sub_tr = mil[mil["NESEP_19"].notna() & mil["FUELRATE"].notna() & (mil["FUELRATE"] > 0)].copy().reset_index(drop=True)
    def _fmat(d):
        a = d["RGEO"].values * d["EPS"].values
        return np.column_stack([
            np.ones(len(d)), np.log(d["NEL"].values), np.log(d["FUELRATE"].values),
            np.log(d["PLTH"].values), np.log(a), np.log(d["q_cyl"].values), d["is_metal_new"].values,
        ])
    b_p = np.linalg.lstsq(_fmat(sub_tr), np.log(sub_tr["NESEP_19"].values), rcond=None)[0]
    sub_fr = mil[mil["FUELRATE"].notna() & (mil["FUELRATE"] > 0)].copy().reset_index(drop=True)
    ln_nesep_hyb = np.where(sub_fr["NESEP_19"].notna(), np.log(sub_fr["NESEP_19"].values), _fmat(sub_fr) @ b_p)
    fr_specs = [
        ("FR_base", None),
        ("FR_plus_lnNESEP_hyb", {"ln_NESEP_hyb": ln_nesep_hyb}),
        ("FR_3tok_indicators", {
            "is_AUGW": (sub_fr["TOK"] == "AUGW").astype(float).values,
            "is_JET": (sub_fr["TOK"] == "JET").astype(float).values,
            "is_JETILW": (sub_fr["TOK"] == "JETILW").astype(float).values,
        }),
        ("FR_3tok_plus_lnNESEP_hyb", {
            "is_AUGW": (sub_fr["TOK"] == "AUGW").astype(float).values,
            "is_JET": (sub_fr["TOK"] == "JET").astype(float).values,
            "is_JETILW": (sub_fr["TOK"] == "JETILW").astype(float).values,
            "ln_NESEP_hyb": ln_nesep_hyb,
        }),
    ]
    fr_ind_wls = {nm: _pack_fit(wls_fit(sub_fr, ENG_COLS, ex, "verdoolaege"), tuple(ex.keys()) if ex else ()) for nm, ex in fr_specs}

    # Exogenous f_GW split tokamak-composition & common-5-tokamak robustness audit on STD5-IL
    common5 = ["AUG", "AUGW", "D3D", "JET", "JETILW"]
    fgw_audit = {}
    for lbl, dm in [
        ("STD5IL_fGW_lt_060", mil[mil["f_GW"] < 0.60]),
        ("STD5IL_fGW_ge_065", mil[mil["f_GW"] >= 0.65]),
        ("common5_fGW_lt_060", mil[(mil["TOK"].isin(common5)) & (mil["f_GW"] < 0.60)]),
        ("common5_fGW_ge_065", mil[(mil["TOK"].isin(common5)) & (mil["f_GW"] >= 0.65)]),
    ]:
        r0 = wls_fit(dm, ENG_COLS, None, "verdoolaege")
        rm = wls_fit(dm, ENG_COLS, {"is_metal_new": dm["is_metal_new"].values}, "verdoolaege")
        # Within-tokamak FE exponents
        within_cols = ["IP", "BT", "NEL", "PLTH", "DELTA1", "KAPPAA", "MEFF"]
        toks_u = sorted(dm["TOK"].unique())
        D_tok = np.column_stack([(dm["TOK"].values == t).astype(float) for t in toks_u])
        Xw_in = np.column_stack([np.log(np.abs(dm[c].values)) for c in within_cols] + [D_tok])
        sw = np.sqrt(verdoolaege_weights(dm["TOK"].values))
        b_fe = np.linalg.lstsq(Xw_in * sw[:, None], np.log(dm["TAUTH"].values) * sw, rcond=None)[0]
        loto_r = {}
        for t in toks_u:
            dl = dm[dm["TOK"] != t]
            if len(dl) > 20 and dl["TOK"].nunique() >= 4:
                loto_r[t] = float(wls_fit(dl, ENG_COLS, None, "verdoolaege")["beta"]["RGEO"])
        fgw_audit[lbl] = {
            "N": r0["N"], "N_toks": int(dm["TOK"].nunique()),
            "tok_counts": dm["TOK"].value_counts().to_dict(),
            "alpha_R": r0["beta"]["RGEO"], "se_cluster_R": r0["se_cluster"]["RGEO"],
            "alpha_R_with_metal": rm["beta"]["RGEO"], "se_cluster_R_with_metal": rm["se_cluster"]["RGEO"],
            "alpha_I": r0["beta"]["IP"], "alpha_n": r0["beta"]["NEL"],
            "within_alpha_I": float(b_fe[0]), "within_alpha_n": float(b_fe[2]),
            "loto_alpha_R": loto_r,
            "loto_alpha_R_range": [float(min(loto_r.values())), float(max(loto_r.values()))] if loto_r else None,
        }

    # Exact R^2(ln R ~ TOK) explaining variance collapse when device indicators are added
    lnR_r2 = {}
    for nm_r, df_r in [
        ("NESEP_gt0", sub),
        ("FUELRATE_gt0", mil[mil["FUELRATE"].notna() & (mil["FUELRATE"] > 0)]),
        ("STD5_IL", mil),
    ]:
        yR = np.log(df_r["RGEO"].values)
        tks = sorted(df_r["TOK"].unique())
        D_t = np.column_stack([(df_r["TOK"].values == t).astype(float) for t in tks])
        b_t = np.linalg.lstsq(D_t, yR, rcond=None)[0]
        res_R = yR - D_t @ b_t
        sd_tot, sd_res = float(np.std(yR)), float(np.std(res_R))
        lnR_r2[nm_r] = {
            "N": int(len(df_r)),
            "N_configs": int(len(tks)),
            "R2_lnR_on_TOK": float(1.0 - np.sum(res_R**2) / np.sum((yR - yR.mean())**2)),
            "sd_lnR_total": sd_tot,
            "sd_lnR_within_TOK": sd_res,
            "sd_collapse_factor": float(sd_tot / sd_res),
        }

    # Tokamak-level leave-one-tokamak-out jackknife SE on full STD5-IL alpha_R
    toks_il = sorted(mil["TOK"].unique())
    K_il = len(toks_il)
    loto_base = np.array([wls_fit(mil[mil["TOK"] != t], ENG_COLS, None, "verdoolaege")["beta"]["RGEO"] for t in toks_il])
    loto_met = np.array([
        wls_fit(mil[mil["TOK"] != t], ENG_COLS, {"is_metal_new": mil[mil["TOK"] != t]["is_metal_new"].values}, "verdoolaege")["beta"]["RGEO"]
        for t in toks_il
    ])
    jk_se = {
        "STD5IL_base_jackknife_se_R": float(np.sqrt((K_il - 1.0) / K_il * np.sum((loto_base - loto_base.mean())**2))),
        "STD5IL_base_loto_range": [float(loto_base.min()), float(loto_base.max())],
        "STD5IL_plus_metal_jackknife_se_R": float(np.sqrt((K_il - 1.0) / K_il * np.sum((loto_met - loto_met.mean())**2))),
        "STD5IL_plus_metal_loto_range": [float(loto_met.min()), float(loto_met.max())],
    }

    # Panel regression dropping RGEO and EPS alongside device indicators (N=1,645)
    panel_cols = ["IP", "BT", "NEL", "PLTH", "DELTA1", "KAPPAA", "MEFF"]
    r_p0 = wls_fit(sub, panel_cols, {"is_AUGW": is_augw, "is_JETILW": is_jet}, "verdoolaege")
    r_p1 = wls_fit(sub, panel_cols, {"is_AUGW": is_augw, "is_JETILW": is_jet, "ln_NESEP": ln_nesep}, "verdoolaege")
    panel_no_R = {
        "short": {"alpha_n": r_p0["beta"]["NEL"], "se_cluster_n": r_p0["se_cluster"]["NEL"], "alpha_I": r_p0["beta"]["IP"], "se_cluster_I": r_p0["se_cluster"]["IP"], "rmse": r_p0["rmse"]},
        "plus_lnNESEP": {"alpha_n": r_p1["beta"]["NEL"], "se_cluster_n": r_p1["se_cluster"]["NEL"], "alpha_I": r_p1["beta"]["IP"], "se_cluster_I": r_p1["se_cluster"]["IP"], "gamma_NESEP": r_p1["beta"]["ln_NESEP"], "se_cluster_NESEP": r_p1["se_cluster"]["ln_NESEP"], "rmse": r_p1["rmse"]},
    }

    # Mundlak REML random-tokamak-intercept decomposition (separating machine-mean ln R from <1% within-device ln R)
    def _reml_mundlak(df_in, extra_Z=None):
        lnR_all = np.log(df_in["RGEO"].values)
        lnR_bar = df_in.groupby("TOK")["RGEO"].transform(lambda s: np.log(s).mean()).values
        lnR_dev = lnR_all - lnR_bar
        cols_noR = [c for c in ENG_COLS if c != "RGEO"]
        X_list = [np.ones(len(df_in))] + [np.log(np.abs(df_in[c].values)) for c in cols_noR] + [lnR_bar, lnR_dev]
        names_m = ["const"] + cols_noR + ["lnR_between", "lnR_within"]
        if extra_Z:
            for k, v in extra_Z.items():
                X_list.append(np.asarray(v, dtype=float))
                names_m.append(k)
        Xm = np.column_stack(X_list)
        ym = np.log(df_in["TAUTH"].values)
        toks_m = df_in["TOK"].values
        grps = [np.where(toks_m == t)[0] for t in sorted(np.unique(toks_m))]
        n_m, p_m = Xm.shape

        def _neg_reml(log_lam):
            lam = np.exp(log_lam)
            XtViX = np.zeros((p_m, p_m))
            XtViy = np.zeros(p_m)
            logdetV = 0.0
            for idx in grps:
                nk = len(idx)
                Xg, yg = Xm[idx], ym[idx]
                c = lam / (1.0 + lam * nk)
                logdetV += np.log(1.0 + lam * nk)
                sX, sy = Xg.sum(0), yg.sum()
                XtViX += Xg.T @ Xg - c * np.outer(sX, sX)
                XtViy += Xg.T @ yg - c * sX * sy
            sign, ld = np.linalg.slogdet(XtViX)
            if sign <= 0:
                return 1e12
            bm = np.linalg.solve(XtViX, XtViy)
            rm = ym - Xm @ bm
            rVir = sum(float(rm[idx] @ rm[idx]) - (lam / (1.0 + lam * len(idx))) * float(rm[idx].sum())**2 for idx in grps)
            return 0.5 * ((n_m - p_m) * np.log(rVir / (n_m - p_m)) + logdetV + ld)

        opt = minimize_scalar(_neg_reml, bounds=(-8.0, 6.0), method="bounded")
        lam = np.exp(opt.x)
        XtViX = np.zeros((p_m, p_m))
        XtViy = np.zeros(p_m)
        for idx in grps:
            nk = len(idx)
            Xg, yg = Xm[idx], ym[idx]
            c = lam / (1.0 + lam * nk)
            sX, sy = Xg.sum(0), yg.sum()
            XtViX += Xg.T @ Xg - c * np.outer(sX, sX)
            XtViy += Xg.T @ yg - c * sX * sy
        cov_inv = np.linalg.inv(XtViX)
        bm = cov_inv @ XtViy
        rm = ym - Xm @ bm
        rVir = sum(float(rm[idx] @ rm[idx]) - (lam / (1.0 + lam * len(idx))) * float(rm[idx].sum())**2 for idx in grps)
        s2_e = rVir / (n_m - p_m)
        se_m = np.sqrt(np.diag(s2_e * cov_inv))
        bd, sd_ = dict(zip(names_m, [float(x) for x in bm])), dict(zip(names_m, [float(x) for x in se_m]))
        return {
            "alpha_R_between": bd["lnR_between"], "se_R_between": sd_["lnR_between"],
            "alpha_R_within": bd["lnR_within"], "se_R_within": sd_["lnR_within"],
            "sigma_tok": float(np.sqrt(lam * s2_e)), "sigma_resid": float(np.sqrt(s2_e)),
        }

    mundlak_reml = {
        "STD5_IL_base": _reml_mundlak(mil),
        "STD5_IL_plus_metal": _reml_mundlak(mil, {"is_metal_new": mil["is_metal_new"].values}),
        "NESEP_gt0_base": _reml_mundlak(sub),
        "NESEP_gt0_plus_lnNESEP": _reml_mundlak(sub, {"ln_NESEP": ln_nesep}),
    }

    # Machine-level design-matrix degrees of freedom & SE multiplier for between-tokamak alpha_R
    db6_cond = {}
    for lbl_d, t_list in [
        ("DB5_NESEP_3configs", ["AUG", "AUGW", "JETILW"]),
        ("plus_CMOD_4configs", ["AUG", "AUGW", "JETILW", "CMOD"]),
        ("plus_CMOD_JETC_5configs", ["AUG", "AUGW", "JET", "JETILW", "CMOD"]),
        ("plus_CMOD_JETC_D3D_JT60U_7configs", ["AUG", "AUGW", "JET", "JETILW", "CMOD", "D3D", "JT60U"]),
        ("all_STD5IL_10configs", sorted(mil["TOK"].unique())),
    ]:
        dm_ = mil[mil["TOK"].isin(t_list)]
        Mt = np.array([[1.0, float(np.log(dm_[dm_["TOK"] == t]["RGEO"]).mean()), float(np.log(dm_[dm_["TOK"] == t]["EPS"]).mean()), 1.0 if t in ("AUGW", "JETILW") else 0.0] for t in sorted(dm_["TOK"].unique())])
        K_ = len(Mt)
        M3 = Mt[:, [0, 1, 3]]
        se_3 = float(0.15 * np.sqrt(np.linalg.inv(M3.T @ M3)[1, 1])) if (K_ >= 3 and np.linalg.matrix_rank(M3) == 3) else None
        se_4 = float(0.15 * np.sqrt(np.linalg.inv(Mt.T @ Mt)[1, 1])) if (K_ >= 4 and np.linalg.matrix_rank(Mt) == 4) else None
        db6_cond[lbl_d] = {
            "K_configs": int(K_),
            "R_min_max": [float(dm_["RGEO"].min()), float(dm_["RGEO"].max())],
            "dof_R_metal": int(K_ - 3),
            "se_R_at_sigma0p15_R_metal": se_3,
            "dof_R_eps_metal": int(K_ - 4),
            "se_R_at_sigma0p15_R_eps_metal": se_4,
        }

    # Classical Errors-in-Variables (EIV) de-attenuation audit for realistic NESEP mapping uncertainty
    w_eiv = verdoolaege_weights(sub["TOK"].values)
    X_eiv = np.column_stack([np.ones(len(sub))] + [np.log(np.abs(sub[c].values)) for c in ENG_COLS] + [is_augw, is_jet, ln_nesep])
    y_eiv = np.log(sub["TAUTH"].values)
    XtWX_eiv = (X_eiv * w_eiv[:, None]).T @ X_eiv
    XtWy_eiv = (X_eiv * w_eiv[:, None]).T @ y_eiv
    sum_w_eiv = float(np.sum(w_eiv))
    b_aux_e = np.linalg.solve(XtWX_eiv[:-1, :-1], XtWX_eiv[:-1, -1])
    res_z_e = ln_nesep - X_eiv[:, :-1] @ b_aux_e
    var_z_cond = float(np.sum(w_eiv * res_z_e**2) / sum_w_eiv)
    eiv_rows = []
    for sig_n in [0.00, 0.10, 0.15, 0.20, 0.25]:
        M_e = XtWX_eiv.copy()
        M_e[-1, -1] -= sum_w_eiv * (sig_n**2)
        b_e = np.linalg.solve(M_e, XtWy_eiv)
        eiv_rows.append({
            "sigma_lnNESEP": sig_n,
            "reliability_ratio": float(1.0 - (sig_n**2) / var_z_cond),
            "gamma_NESEP": float(b_e[-1]),
            "alpha_n": float(b_e[3]),
            "alpha_I": float(b_e[1]),
            "alpha_R": float(b_e[5]),
        })
    nesep_eiv = {
        "conditional_sd_lnNESEP": float(np.sqrt(var_z_cond)),
        "deattenuation_table": eiv_rows,
    }

    # Within-device Kadomtsev-implied dimensionless exponents (dropping R & EPS; holding strictly scale-invariant n_sepN fixed)
    def _kad_dimless(b):
        I_, B_, n_, P_ = b["IP"], b["BT"], b["NEL"], b["PLTH"]
        anu_ = -0.25 * (1.0 + (I_ + B_ + 2.0 * P_) / (1.0 + P_))
        arho_ = 6.0 * anu_ - 2.0 * n_ / (1.0 + P_)
        abet_ = 1.0 - 1.0 / (1.0 + P_) - 0.5 * arho_ + 2.0 * anu_
        aq_ = -anu_ - I_ / (1.0 + P_)
        aR_k = 1.25 + 2.0 * n_ + 1.25 * B_ + 0.25 * I_ + 0.75 * P_
        return {"alpha_R_Kad": float(aR_k), "alpha_rho": float(arho_), "alpha_beta": float(abet_), "alpha_nu": float(anu_), "alpha_q": float(aq_), "alpha_I": float(I_), "alpha_B": float(B_), "alpha_n": float(n_), "alpha_P": float(P_)}

    ln_nsepN = np.log(sub["nesep_nel"].values)
    r_p_nsepN = wls_fit(sub, panel_cols, {"is_AUGW": is_augw, "is_JETILW": is_jet, "ln_nsepN": ln_nsepN}, "verdoolaege")
    # Shot-cluster bootstrap (B=1000) for within-device panel alpha_R_Kad shift under strictly scale-invariant ln(n_sepN)
    sh_s = sub["SHOT"].values
    u_shs = np.unique(sh_s)
    sh_map = {s: np.where(sh_s == s)[0] for s in u_shs}
    X_p0 = np.column_stack([np.ones(len(sub))] + [np.log(np.abs(sub[c].values)) for c in panel_cols] + [is_augw, is_jet])
    X_p1 = np.column_stack([X_p0, ln_nsepN])
    rng_k = np.random.default_rng(888)
    k0s, k1s, dks = [], [], []
    for _ in range(1000):
        samp = rng_k.choice(u_shs, size=len(u_shs), replace=True)
        idx = np.concatenate([sh_map[s] for s in samp])
        sw_k = np.sqrt(w_eiv[idx])
        bb0 = np.linalg.lstsq(X_p0[idx] * sw_k[:, None], y_eiv[idx] * sw_k, rcond=None)[0]
        bb1 = np.linalg.lstsq(X_p1[idx] * sw_k[:, None], y_eiv[idx] * sw_k, rcond=None)[0]
        v0 = 1.25 + 2.0 * bb0[3] + 1.25 * bb0[2] + 0.25 * bb0[1] + 0.75 * bb0[4]
        v1 = 1.25 + 2.0 * bb1[3] + 1.25 * bb1[2] + 0.25 * bb1[1] + 0.75 * bb1[4]
        k0s.append(v0); k1s.append(v1); dks.append(v1 - v0)

    def _fe_fit(df_fe):
        tks_fe = sorted(df_fe["TOK"].unique())[1:]
        ex_fe = {f"t_{t}": (df_fe["TOK"].values == t).astype(float) for t in tks_fe}
        return _kad_dimless(wls_fit(df_fe, panel_cols, ex_fe, "verdoolaege")["beta"])

    within_kad = {
        "STD5_IL_within_FE": _fe_fit(mil),
        "STD5_IL_fGW_lt_060_within_FE": _fe_fit(mil[mil["f_GW"] < 0.60]),
        "STD5_IL_fGW_ge_065_within_FE": _fe_fit(mil[mil["f_GW"] >= 0.65]),
        "NESEP_panel_short": _kad_dimless(r_p0["beta"]),
        "NESEP_panel_plus_ln_nsepN": _kad_dimless(r_p_nsepN["beta"]),
        "NESEP_panel_short_aR_Kad_ci95": [float(x) for x in np.percentile(k0s, [2.5, 97.5])],
        "NESEP_panel_plus_ln_nsepN_aR_Kad_ci95": [float(x) for x in np.percentile(k1s, [2.5, 97.5])],
        "NESEP_panel_delta_aR_Kad": float(_kad_dimless(r_p_nsepN["beta"])["alpha_R_Kad"] - _kad_dimless(r_p0["beta"])["alpha_R_Kad"]),
        "NESEP_panel_delta_aR_Kad_ci95": [float(x) for x in np.percentile(dks, [2.5, 97.5])],
    }

    # Shot-clustered Wald test of exact Kadomtsev scale invariance (Delta_Kad = 0)
    def _wald_kad(df_k, ex_k=None):
        X_l = [np.ones(len(df_k))] + [np.log(np.abs(df_k[c].values)) for c in ENG_COLS]
        nms = ["const"] + list(ENG_COLS)
        if ex_k:
            for k, v in ex_k.items():
                X_l.append(np.asarray(v, dtype=float))
                nms.append(k)
        Xk = np.column_stack(X_l)
        yk = np.log(df_k["TAUTH"].values)
        wk = verdoolaege_weights(df_k["TOK"].values)
        XtWXk = (Xk * wk[:, None]).T @ Xk
        XtWXk_inv = np.linalg.inv(XtWXk)
        bk = XtWXk_inv @ ((Xk * wk[:, None]).T @ yk)
        rk = yk - Xk @ bk
        G_k = np.zeros((Xk.shape[1], Xk.shape[1]))
        grp_k = pd.DataFrame({"t": df_k["TOK"].values, "s": df_k["SHOT"].values}).groupby(["t", "s"]).indices
        for idx_k in grp_k.values():
            gv = (Xk[idx_k] * (wk[idx_k] * rk[idx_k])[:, None]).sum(axis=0)
            G_k += np.outer(gv, gv)
        n_clk = len(grp_k)
        cov_k = (n_clk / (n_clk - 1.0)) * (XtWXk_inv @ G_k @ XtWXk_inv)
        c_vec = np.zeros(len(nms))
        c_vec[nms.index("RGEO")] = 1.0
        c_vec[nms.index("NEL")] = -2.0
        c_vec[nms.index("BT")] = -1.25
        c_vec[nms.index("IP")] = -0.25
        c_vec[nms.index("PLTH")] = -0.75
        dk_val = float(c_vec @ bk - 1.25)
        se_dk = float(np.sqrt(c_vec @ cov_k @ c_vec))
        z_dk = float(dk_val / se_dk)
        return {"Delta_Kad": dk_val, "se_cluster": se_dk, "z": z_dk, "p_two_sided": float(2.0 * norm.sf(abs(z_dk)))}

    kad_wald = {
        "STD5_IL_base": _wald_kad(mil),
        "STD5_IL_plus_metal": _wald_kad(mil, {"is_metal_new": mil["is_metal_new"].values}),
        "STD5_IL_fGW_lt_060": _wald_kad(mil[mil["f_GW"] < 0.60]),
        "STD5_IL_fGW_ge_065": _wald_kad(mil[mil["f_GW"] >= 0.65]),
    }

    # 8. Continuous Bayesian / GLS machine-offset prior-sensitivity curve
    #    y = X beta + Z_tok u + e, u ~ N(0, sigma_tok^2 I_K), interpolating
    #    pooled WLS (sigma_tok = 0) to unconstrained device FE (sigma_tok = inf).
    def _bayes_tok_prior_curve(df_b, extra_Z_b=None):
        X_l = [np.ones(len(df_b))]
        nms_b = ["const"]
        for c_b in ENG_COLS:
            X_l.append(np.log(np.abs(df_b[c_b].values.astype(float))))
            nms_b.append(c_b)
        if extra_Z_b is not None:
            for k_b, v_b in extra_Z_b.items():
                X_l.append(np.asarray(v_b, dtype=float))
                nms_b.append(k_b)
        X_b = np.column_stack(X_l)
        y_b = np.log(df_b["TAUTH"].values.astype(float))
        toks_b = df_b["TOK"].values
        shots_b = df_b["SHOT"].values
        w_b = verdoolaege_weights(toks_b)
        utoks_b = sorted(np.unique(toks_b))
        K_b = len(utoks_b)
        Z_b = np.column_stack([(toks_b == t).astype(float) for t in utoks_b])
        w_grp_b = Z_b.T @ w_b
        def _demean_w(M_in):
            gs = Z_b.T @ (M_in * w_b[:, None] if M_in.ndim == 2 else M_in * w_b)
            return M_in - Z_b @ (gs / (w_grp_b[:, None] if M_in.ndim == 2 else w_grp_b))
        X_nc = X_b[:, 1:]
        Xd_b = _demean_w(X_nc)
        yd_b = _demean_w(y_b)
        XtWXd_b = Xd_b.T @ (Xd_b * w_b[:, None])
        b_fe_b = np.linalg.solve(XtWXd_b, Xd_b.T @ (yd_b * w_b))
        r_fe_b = yd_b - Xd_b @ b_fe_b
        dof_fe_b = len(y_b) - X_nc.shape[1] - K_b
        s2_fe_b = float(np.sum(w_b * r_fe_b ** 2) / dof_fe_b)
        cids_b = pd.factorize(pd.Series(toks_b).astype(str) + "_" + pd.Series(shots_b).astype(str))[0]
        G_b = int(cids_b.max() + 1)
        curve = []
        for sig in [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, np.inf]:
            if sig == 0.0:
                XtWX_b = X_b.T @ (X_b * w_b[:, None])
                XtWX_inv_b = np.linalg.inv(XtWX_b)
                beta_b = XtWX_inv_b @ (X_b.T @ (w_b * y_b))
                res_b = y_b - X_b @ beta_b
                s2_p = float(np.sum(w_b * res_b ** 2) / (len(y_b) - X_b.shape[1]))
                se_mod = np.sqrt(np.diag(s2_p * XtWX_inv_b))
                cs_b = np.zeros((G_b, X_b.shape[1]))
                np.add.at(cs_b, cids_b, X_b * (w_b * res_b)[:, None])
                dfc_b = (G_b / max(G_b - 1, 1)) * ((len(y_b) - 1) / max(len(y_b) - X_b.shape[1], 1))
                se_cr = np.sqrt(np.diag(dfc_b * (XtWX_inv_b @ (cs_b.T @ cs_b) @ XtWX_inv_b)))
                b_m, sm_m, sc_m = dict(zip(nms_b, beta_b)), dict(zip(nms_b, se_mod)), dict(zip(nms_b, se_cr))
            elif np.isinf(sig):
                XtWXd_inv_b = np.linalg.inv(XtWXd_b)
                se_mod = np.sqrt(np.diag(s2_fe_b * XtWXd_inv_b))
                cs_b = np.zeros((G_b, X_nc.shape[1]))
                np.add.at(cs_b, cids_b, Xd_b * (w_b * r_fe_b)[:, None])
                dfc_b = (G_b / max(G_b - 1, 1)) * ((len(y_b) - 1) / max(dof_fe_b, 1))
                se_cr = np.sqrt(np.diag(dfc_b * (XtWXd_inv_b @ (cs_b.T @ cs_b) @ XtWXd_inv_b)))
                b_m, sm_m, sc_m = dict(zip(nms_b[1:], b_fe_b)), dict(zip(nms_b[1:], se_mod)), dict(zip(nms_b[1:], se_cr))
            else:
                lam_b = s2_fe_b / (sig ** 2)
                def _apply_weff(M_in):
                    WM = M_in * w_b[:, None] if M_in.ndim == 2 else M_in * w_b
                    ZtWM = Z_b.T @ WM
                    corr = Z_b @ (ZtWM / ((w_grp_b + lam_b)[:, None] if M_in.ndim == 2 else (w_grp_b + lam_b)))
                    return WM - (corr * w_b[:, None] if M_in.ndim == 2 else corr * w_b)
                WX_eff = _apply_weff(X_b)
                Wy_eff = _apply_weff(y_b)
                cov_mod = np.linalg.inv((X_b.T @ WX_eff) / s2_fe_b)
                beta_b = cov_mod @ ((X_b.T @ Wy_eff) / s2_fe_b)
                res_m = y_b - X_b @ beta_b
                u_hat = (Z_b.T @ (w_b * res_m)) / (w_grp_b + lam_b)
                Vinv_Z = (Z_b * w_b[:, None]) * (lam_b / (w_grp_b + lam_b))[None, :] / s2_fe_b
                XtVinvZ = X_b.T @ Vinv_Z
                cov_u = (sig ** 2) * (cov_mod @ (XtVinvZ @ XtVinvZ.T) @ cov_mod)
                e_w = res_m - Z_b @ u_hat
                cs_b = np.zeros((G_b, X_b.shape[1]))
                np.add.at(cs_b, cids_b, (WX_eff / s2_fe_b) * e_w[:, None])
                dfc_b = (G_b / max(G_b - 1, 1)) * ((len(y_b) - 1) / max(len(y_b) - X_b.shape[1], 1))
                cov_cr = cov_u + dfc_b * (cov_mod @ (cs_b.T @ cs_b) @ cov_mod)
                b_m = dict(zip(nms_b, beta_b))
                sm_m = dict(zip(nms_b, np.sqrt(np.diag(cov_mod))))
                sc_m = dict(zip(nms_b, np.sqrt(np.diag(cov_cr))))
            entry_b = {
                "sigma_tok": "inf" if np.isinf(sig) else float(sig),
                "alpha_R": float(b_m["RGEO"]),
                "se_model_R": float(sm_m["RGEO"]),
                "se_cr_R": float(sc_m["RGEO"]),
                "alpha_n": float(b_m["NEL"]),
                "se_cr_n": float(sc_m["NEL"]),
                "alpha_I": float(b_m["IP"]),
                "se_cr_I": float(sc_m["IP"]),
            }
            if extra_Z_b is not None:
                for k_b in extra_Z_b:
                    entry_b[f"gamma_{k_b}"] = float(b_m[k_b])
                    entry_b[f"se_cr_{k_b}"] = float(sc_m[k_b])
            curve.append(entry_b)
        return {"N": int(len(df_b)), "K_toks": int(K_b), "within_residual_sd": float(np.sqrt(np.mean(r_fe_b ** 2))), "curve": curve}

    sub_sep_b = mil[mil["NESEP_19"].notna()].copy().reset_index(drop=True)
    bayes_prior_curve = {
        "NESEP_gt0_short": _bayes_tok_prior_curve(sub_sep_b, None),
        "NESEP_gt0_plus_lnNESEP": _bayes_tok_prior_curve(sub_sep_b, {"ln_NESEP": np.log(sub_sep_b["NESEP_19"].values)}),
        "STD5_IL_short": _bayes_tok_prior_curve(mil, None),
    }

    return {
        "rgeo_variation_NESEP_gt0": rgeo_stats_nesep,
        "lnR_between_device_R2": lnR_r2,
        "STD5IL_tokamak_jackknife_SE": jk_se,
        "kadomtsev_wald_tests": kad_wald,
        "bayesian_machine_offset_prior_curve": bayes_prior_curve,
        "mundlak_reml_between_vs_within_R": mundlak_reml,
        "machine_level_design_conditioning": db6_cond,
        "nesep_eiv_deattenuation": nesep_eiv,
        "within_device_kadomtsev_panel": within_kad,
        "NESEP_gt0_device_indicator_refits_WLS": nesep_ind_wls,
        "NESEP_gt0_device_indicator_refits_OLS": nesep_ind_ols,
        "NESEP_gt0_device_indicator_bootstrap_1000": boot_ind,
        "NESEP_gt0_panel_no_R_EPS_WLS": panel_no_R,
        "NESEP_gt0_single_device_OLS": single_dev,
        "FUELRATE_gt0_device_indicator_refits_WLS": fr_ind_wls,
        "STD5IL_fGW_composition_audit": fgw_audit,
    }


def two_point_sol_proxy_and_nonlinear_std5il(mil):
    """
    Train & shot-grouped 5-fold cross-validate a Two-Point SOL physics proxy for ln(NESEP)
    on the N=1,645 direct NESEP>0 subset, apply to N=2,857 FUELRATE>0 (bringing in JET-C!),
    and test nonlinear high-f_GW / wall-threshold models on full STD5-IL (N=5,259).
    """
    # Subset with both NESEP > 0 and FUELRATE > 0 (AUG, AUGW, JETILW)
    sub_tr = mil[mil["NESEP_19"].notna() & mil["FUELRATE"].notna() & (mil["FUELRATE"] > 0)].copy().reset_index(drop=True)
    # Two-Point / Silvagni (2026) physics features:
    # ln(n_e,sep) ~ c0 + c1*ln(NEL) + c2*ln(FUELRATE) + c3*ln(PLTH) + c4*ln(a) + c5*ln(q_cyl) + c6*is_metal_new
    def feat_mat(d):
        a = d["RGEO"].values * d["EPS"].values
        return np.column_stack([
            np.ones(len(d)),
            np.log(d["NEL"].values),
            np.log(d["FUELRATE"].values),
            np.log(d["PLTH"].values),
            np.log(a),
            np.log(d["q_cyl"].values),
            d["is_metal_new"].values,
        ])
    feat_names = ["const", "ln_NEL", "ln_FUELRATE", "ln_PLTH", "ln_a", "ln_qcyl", "is_metal_new"]
    X_tr = feat_mat(sub_tr)
    y_tr = np.log(sub_tr["NESEP_19"].values)

    # 5-fold shot-grouped CV
    shots_uniq = sub_tr["SHOT"].unique()
    rng = np.random.default_rng(7)
    perm = rng.permutation(len(shots_uniq))
    folds = np.array_split(shots_uniq[perm], 5)
    oof_pred = np.zeros(len(sub_tr))
    for k in range(5):
        val_m = sub_tr["SHOT"].isin(folds[k]).values
        b_k = np.linalg.lstsq(X_tr[~val_m], y_tr[~val_m], rcond=None)[0]
        oof_pred[val_m] = X_tr[val_m] @ b_k
    cv_rmse = float(np.sqrt(np.mean((y_tr - oof_pred)**2)))
    cv_r2 = float(1.0 - np.sum((y_tr - oof_pred)**2) / np.sum((y_tr - y_tr.mean())**2))
    within_1p5 = float(np.mean((np.exp(oof_pred) / np.exp(y_tr) >= 1 / 1.5) & (np.exp(oof_pred) / np.exp(y_tr) <= 1.5)))

    # Full fit on training set
    b_proxy = np.linalg.lstsq(X_tr, y_tr, rcond=None)[0]

    # Apply to N=2,857 FUELRATE>0 subset (AUG, AUGW, JET-C, JET-ILW)
    sub_fr = mil[mil["FUELRATE"].notna() & (mil["FUELRATE"] > 0)].copy()
    ln_nesep_hat = feat_mat(sub_fr) @ b_proxy
    # Use measured NESEP where available, proxy where missing (JET-C and AUGW missing rows)
    ln_nesep_hyb = np.where(sub_fr["NESEP_19"].notna(), np.log(sub_fr["NESEP_19"].values), ln_nesep_hat)
    ln_fsep_hyb = ln_nesep_hyb - np.log(sub_fr["nGW_19"].values)
    fwl_fr_nesep = fwl_ovb_decomposition(sub_fr, {"ln_NESEP_hyb": ln_nesep_hyb})
    fwl_fr_fsep = fwl_ovb_decomposition(sub_fr, {"ln_fsepGW_hyb": ln_fsep_hyb})
    fwl_fr_fsep_wall = fwl_ovb_decomposition(sub_fr, {"ln_fsepGW_hyb": ln_fsep_hyb, "is_metal": sub_fr["is_metal_new"].values})

    # Full STD5-IL (N=5,259): centered quadratic curvature (orthogonal to linear ln f_GW at median)
    # + clean exogenous f_GW regime split (<0.60 vs >=0.65) + hinge sensitivity
    f_med = float(np.median(mil["f_GW"].values))
    quad_fGW = (np.log(mil["f_GW"].values / f_med)) ** 2
    fwl_full_quad = fwl_ovb_decomposition(mil, {
        "quad_ln_fGW": quad_fGW,
        "is_metal_new": mil["is_metal_new"].values,
    })

    fgw_regime_splits = {}
    for lbl, m in [
        ("f_GW<0.60", mil["f_GW"].values < 0.60),
        ("f_GW>=0.60", mil["f_GW"].values >= 0.60),
        ("f_GW<0.65", mil["f_GW"].values < 0.65),
        ("f_GW>=0.65", mil["f_GW"].values >= 0.65),
    ]:
        rs = wls_fit(mil[m], ENG_COLS, None, "verdoolaege")
        fgw_regime_splits[lbl] = {
            "N": rs["N"], "N_shots": rs["N_shots"], "rmse": rs["rmse"], "tau_ITER": rs["tau_ITER"],
            "alpha_R": rs["beta"]["RGEO"], "se_cluster_R": rs["se_cluster"]["RGEO"],
            "alpha_I": rs["beta"]["IP"], "alpha_R_plus_I": rs["beta"]["RGEO"] + rs["beta"]["IP"],
            "alpha_B": rs["beta"]["BT"], "alpha_n": rs["beta"]["NEL"],
            "alpha_P": rs["beta"]["PLTH"], "alpha_eps": rs["beta"]["EPS"],
        }

    hinge_fGW = np.maximum(0.0, np.log(mil["f_GW"].values / 0.55))
    fwl_full_hinge = fwl_ovb_decomposition(mil, {
        "hinge_fGW_055": hinge_fGW,
        "is_metal_new": mil["is_metal_new"].values,
    })
    hinge_sensitivity = []
    for fc in [0.45, 0.50, 0.55, 0.60, 0.65, 0.70]:
        h_fc = np.maximum(0.0, np.log(mil["f_GW"].values / fc))
        rf = fwl_ovb_decomposition(mil, {"hinge_fGW": h_fc, "is_metal_new": mil["is_metal_new"].values})
        hinge_sensitivity.append({
            "fc": fc, "frac_active": float(np.mean(mil["f_GW"].values > fc)),
            "rmse_ext": rf["rmse_ext"], "gamma_hinge": rf["gamma"]["hinge_fGW"],
            "gamma_hinge_se": rf["gamma_se_cluster"]["hinge_fGW"],
            "gamma_metal": rf["gamma"]["is_metal_new"],
            "alpha_R_ext": rf["ext_beta"]["RGEO"], "alpha_I_ext": rf["ext_beta"]["IP"],
            "alpha_n_ext": rf["ext_beta"]["NEL"], "alpha_eps_ext": rf["ext_beta"]["EPS"],
        })

    return {
        "sol_proxy_train_N": int(len(sub_tr)),
        "sol_proxy_tok_counts": sub_tr["TOK"].value_counts().to_dict(),
        "sol_proxy_coeffs": dict(zip(feat_names, [float(b) for b in b_proxy])),
        "sol_proxy_5fold_shot_CV_rmse": cv_rmse,
        "sol_proxy_5fold_shot_CV_r2": cv_r2,
        "sol_proxy_within_factor_1p5": within_1p5,
        "fuelrate_subset_N": int(len(sub_fr)),
        "fuelrate_subset_toks": sub_fr["TOK"].value_counts().to_dict(),
        "fwl_fuelrate_hybrid_NESEP": {
            "rmse_short": fwl_fr_nesep["rmse_short"], "rmse_ext": fwl_fr_nesep["rmse_ext"],
            "gamma": fwl_fr_nesep["gamma"], "gamma_se_cluster": fwl_fr_nesep["gamma_se_cluster"],
            "alpha_R_short": fwl_fr_nesep["short_beta"]["RGEO"], "alpha_R_ext": fwl_fr_nesep["ext_beta"]["RGEO"],
            "alpha_I_short": fwl_fr_nesep["short_beta"]["IP"], "alpha_I_ext": fwl_fr_nesep["ext_beta"]["IP"],
            "alpha_n_short": fwl_fr_nesep["short_beta"]["NEL"], "alpha_n_ext": fwl_fr_nesep["ext_beta"]["NEL"],
        },
        "fwl_fuelrate_hybrid_fsepGW": {
            "rmse_short": fwl_fr_fsep["rmse_short"], "rmse_ext": fwl_fr_fsep["rmse_ext"],
            "gamma": fwl_fr_fsep["gamma"],
            "alpha_R_short": fwl_fr_fsep["short_beta"]["RGEO"], "alpha_R_ext": fwl_fr_fsep["ext_beta"]["RGEO"],
            "alpha_I_short": fwl_fr_fsep["short_beta"]["IP"], "alpha_I_ext": fwl_fr_fsep["ext_beta"]["IP"],
            "alpha_n_short": fwl_fr_fsep["short_beta"]["NEL"], "alpha_n_ext": fwl_fr_fsep["ext_beta"]["NEL"],
        },
        "fwl_fuelrate_hybrid_fsepGW_plus_wall": {
            "rmse_short": fwl_fr_fsep_wall["rmse_short"], "rmse_ext": fwl_fr_fsep_wall["rmse_ext"],
            "gamma": fwl_fr_fsep_wall["gamma"], "gamma_se_cluster": fwl_fr_fsep_wall["gamma_se_cluster"],
            "alpha_R_short": fwl_fr_fsep_wall["short_beta"]["RGEO"], "alpha_R_ext": fwl_fr_fsep_wall["ext_beta"]["RGEO"],
            "alpha_I_short": fwl_fr_fsep_wall["short_beta"]["IP"], "alpha_I_ext": fwl_fr_fsep_wall["ext_beta"]["IP"],
            "alpha_n_short": fwl_fr_fsep_wall["short_beta"]["NEL"], "alpha_n_ext": fwl_fr_fsep_wall["ext_beta"]["NEL"],
        },
        "full_STD5IL_centered_quad_metal": {
            "f_GW_median": f_med,
            "rmse_short": fwl_full_quad["rmse_short"], "rmse_ext": fwl_full_quad["rmse_ext"],
            "gamma": fwl_full_quad["gamma"], "gamma_se_cluster": fwl_full_quad["gamma_se_cluster"],
            "alpha_R_ext": fwl_full_quad["ext_beta"]["RGEO"], "alpha_I_ext": fwl_full_quad["ext_beta"]["IP"],
            "alpha_n_ext": fwl_full_quad["ext_beta"]["NEL"],
        },
        "full_STD5IL_exogenous_fGW_splits": fgw_regime_splits,
        "full_STD5IL_nonlinear_hinge_metal": {
            "rmse_short": fwl_full_hinge["rmse_short"], "rmse_ext": fwl_full_hinge["rmse_ext"],
            "gamma": fwl_full_hinge["gamma"], "gamma_se_cluster": fwl_full_hinge["gamma_se_cluster"],
            "alpha_R_short": fwl_full_hinge["short_beta"]["RGEO"], "alpha_R_ext": fwl_full_hinge["ext_beta"]["RGEO"],
            "alpha_I_short": fwl_full_hinge["short_beta"]["IP"], "alpha_I_ext": fwl_full_hinge["ext_beta"]["IP"],
            "alpha_n_short": fwl_full_hinge["short_beta"]["NEL"], "alpha_n_ext": fwl_full_hinge["ext_beta"]["NEL"],
            "alpha_B_short": fwl_full_hinge["short_beta"]["BT"], "alpha_B_ext": fwl_full_hinge["ext_beta"]["BT"],
            "alpha_eps_short": fwl_full_hinge["short_beta"]["EPS"], "alpha_eps_ext": fwl_full_hinge["ext_beta"]["EPS"],
        },
        "full_STD5IL_hinge_sensitivity": hinge_sensitivity,
    }


def main():
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    m5 = add_physics_columns(pd.read_csv(DATA_PATH, low_memory=False))
    mil = m5[m5["IN_STD5_IL"] == 1].copy().reset_index(drop=True)

    # 1. Exact Symbolic Theorems
    theorems = symbolic_theorems()

    # 2. Exact Benchmark Reproductions (Verdoolaege 2021 ITPA20 & ITPA20-IL)
    b_itpa20 = wls_fit(m5, ENG_COLS, None, "verdoolaege")
    b_itpa20il = wls_fit(mil, ENG_COLS, None, "verdoolaege")
    b_itpa20il_ols = wls_fit(mil, ENG_COLS, None, "ols")
    b_itpa20il_eq = wls_fit(mil, ENG_COLS, None, "equal_tok")

    def clean_fit(r):
        return {k: v for k, v in r.items() if not k.startswith("_")}

    # 3. Waterfall progression: STD5 -> drop STs -> drop ASDEX+PDX -> STD5-IL -> drop AUGW+JETILW -> High-Z
    waterfall = {}
    for lbl, d, cols in [
        ("STD5_no_delta", m5, ["IP", "BT", "NEL", "PLTH", "RGEO", "KAPPAA", "EPS", "MEFF"]),
        ("STD5_ITPA20", m5, ENG_COLS),
        ("STD5_drop_STs", m5[~m5["TOK"].isin(["NSTX", "MAST", "START"])], ENG_COLS),
        ("STD5_drop_STs_ASDEX_PDX", m5[~m5["TOK"].isin(["NSTX", "MAST", "START", "ASDEX", "PDX"])], ENG_COLS),
        ("STD5_IL_ITPA20IL", mil, ENG_COLS),
        ("STD5_IL_no_delta", mil, ["IP", "BT", "NEL", "PLTH", "RGEO", "KAPPAA", "EPS", "MEFF"]),
        ("STD5_IL_drop_AUGW_JETILW", mil[~mil["TOK"].isin(["AUGW", "JETILW"])], ENG_COLS),
        ("STD5_IL_HighZ_only", mil[mil["TOK"].isin(["AUGW", "JETILW", "CMOD"])], ENG_COLS),
        ("STD5_IL_AUG_JET_4devs", mil[mil["TOK"].isin(["AUG", "AUGW", "JET", "JETILW"])], ENG_COLS),
    ]:
        r = wls_fit(d, cols, None, "verdoolaege")
        waterfall[lbl] = {
            "N": r["N"], "N_shots": r["N_shots"], "rmse": r["rmse"], "r2": r["r2"],
            "alpha_R": r["beta"]["RGEO"], "alpha_I": r["beta"]["IP"],
            "alpha_R_plus_I": r["beta"]["RGEO"] + r["beta"]["IP"],
            "alpha_B": r["beta"]["BT"], "alpha_n": r["beta"]["NEL"],
            "alpha_P": r["beta"]["PLTH"], "alpha_eps": r["beta"]["EPS"],
            "se_cluster_R": r["se_cluster"]["RGEO"],
            "tau_ITER": r["tau_ITER"],
        }

    # 4. Data Hygiene Audit for NESEP in STD5-IL
    nesep_audit = {
        "STD5_IL_total": int(len(mil)),
        "NESEP_non_null": int(mil["NESEP"].notna().sum()),
        "NESEP_placeholder_zero": int(((mil["NESEP"].notna()) & (mil["NESEP"] == 0)).sum()),
        "NESEP_placeholder_zero_by_tok": mil[mil["NESEP"] == 0]["TOK"].value_counts().to_dict(),
        "NESEP_valid_positive": int(mil["NESEP_19"].notna().sum()),
        "NESEP_valid_positive_by_tok": mil[mil["NESEP_19"].notna()]["TOK"].value_counts().to_dict(),
    }

    # 5. Exact FWL OVB Decompositions
    sub_sep = mil[mil["NESEP_19"].notna()].copy()
    fwl_results = {
        "NESEP_gt0_ln_NESEP": fwl_ovb_decomposition(sub_sep, {"ln_NESEP": np.log(sub_sep["NESEP_19"].values)}),
        "NESEP_gt0_ln_fsepGW": fwl_ovb_decomposition(sub_sep, {"ln_fsepGW": np.log(sub_sep["f_sep_GW"].values)}),
        "NESEP_gt0_ln_nesep_nel": fwl_ovb_decomposition(sub_sep, {"ln_nesep_nel": np.log(sub_sep["nesep_nel"].values)}),
        "NESEP_gt0_ln_alpha_t": fwl_ovb_decomposition(sub_sep, {"ln_alpha_t": np.log(sub_sep["alpha_t"].values)}),
        "NESEP_gt0_ln_fsepGW_plus_wall": fwl_ovb_decomposition(sub_sep, {
            "ln_fsepGW": np.log(sub_sep["f_sep_GW"].values),
            "is_W_wall": (sub_sep["TOK"] != "AUG").astype(float).values,
        }),
        "NESEP_gt0_ln_alpha_t_plus_wall": fwl_ovb_decomposition(sub_sep, {
            "ln_alpha_t": np.log(sub_sep["alpha_t"].values),
            "is_W_wall": (sub_sep["TOK"] != "AUG").astype(float).values,
        }),
        "NESEP_gt0_ln_fsepGW_plus_peaking": fwl_ovb_decomposition(sub_sep, {
            "ln_fsepGW": np.log(sub_sep["f_sep_GW"].values),
            "ln_ne_peak": np.log(sub_sep["ne_peak"].values),
        }),
        "NESEP_gt0_OLS_ln_NESEP": fwl_ovb_decomposition(sub_sep, {"ln_NESEP": np.log(sub_sep["NESEP_19"].values)}, weight_mode="ols"),
        "STD5IL_is_metal_new": fwl_ovb_decomposition(mil, {"is_metal_new": mil["is_metal_new"].values}),
        "STD5IL_ln_ne_peak": fwl_ovb_decomposition(mil, {"ln_ne_peak": np.log(mil["ne_peak"].values)}),
        "STD5IL_f_rad": fwl_ovb_decomposition(mil, {"f_rad": mil["f_rad"].values}),
        "STD5IL_FUELRATE_gt0": fwl_ovb_decomposition(
            mil[mil["FUELRATE"].notna() & (mil["FUELRATE"] > 0)],
            {"ln_FUELRATE": np.log(mil[mil["FUELRATE"].notna() & (mil["FUELRATE"] > 0)]["FUELRATE"].values)},
        ),
    }

    # 6. Shot-Clustered Bootstrap (B=1000) for key models
    boot_std5il = shot_cluster_bootstrap_wls(mil, None, n_boot=1000, seed=42)
    boot_nesep_short = shot_cluster_bootstrap_wls(sub_sep, None, n_boot=1000, seed=43)
    boot_nesep_ext = shot_cluster_bootstrap_wls(sub_sep, {"ln_NESEP": np.log(sub_sep["NESEP_19"].values)}, n_boot=1000, seed=44)
    boot_fsep_ext = shot_cluster_bootstrap_wls(sub_sep, {"ln_fsepGW": np.log(sub_sep["f_sep_GW"].values)}, n_boot=1000, seed=45)

    # 7. Collinearity, Influence (DFBETA_R), LOTO, Within/Between, Ridge
    collin = collinearity_and_influence(mil)

    # 8. Matched-Discharge Analysis & Regime Stratification
    matched = matched_discharge_analysis(mil)

    # 9. Two-Point SOL Proxy & Full STD5-IL Nonlinear Threshold Analysis
    sol_proxy = two_point_sol_proxy_and_nonlinear_std5il(mil)

    # 9b. Explicit alpha_R Identifiability Audit on 2-machine subsets & f_GW composition
    ident_audit = size_identifiability_audit(mil)

    # 10. Per-tokamak summary table (sanitize NaN -> None for strict RFC-8259 JSON)
    tok_summary_df = mil.groupby("TOK").agg(
        N=("TAUTH", "count"),
        N_shots=("SHOT", "nunique"),
        RGEO_med=("RGEO", "median"),
        H98_med=("H98", "median"),
        H20_med=("H20", "median"),
        f_GW_med=("f_GW", "median"),
        f_sep_GW_med=("f_sep_GW", "median"),
        nu_star_med=("nu_star", "median"),
        ne_peak_med=("ne_peak", "median"),
    ).round(4)
    tok_summary = {
        k: {kk: (None if pd.isna(vv) else vv) for kk, vv in row.items()}
        for k, row in tok_summary_df.to_dict(orient="index").items()
    }

    results = {
        "theorems": theorems,
        "benchmarks": {
            "ITPA20_WLS": clean_fit(b_itpa20),
            "ITPA20_IL_WLS": clean_fit(b_itpa20il),
            "ITPA20_IL_OLS": clean_fit(b_itpa20il_ols),
            "ITPA20_IL_equal_tok": clean_fit(b_itpa20il_eq),
        },
        "waterfall": waterfall,
        "nesep_audit": nesep_audit,
        "fwl_ovb": fwl_results,
        "shot_bootstrap_1000": {
            "STD5_IL": boot_std5il,
            "NESEP_gt0_short": boot_nesep_short,
            "NESEP_gt0_plus_lnNESEP": boot_nesep_ext,
            "NESEP_gt0_plus_lnfsepGW": boot_fsep_ext,
        },
        "collinearity_and_influence": collin,
        "matched_discharges": matched,
        "sol_proxy_and_nonlinear": sol_proxy,
        "size_identifiability_audit": ident_audit,
        "tokamak_summary": tok_summary,
    }

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2, allow_nan=False)

    # Print crisp executive verification summary
    print("=== PART 1 COMPLETE: KEY VERIFIED NUMBERS ===")
    print(f"Theorem 1 Kadomtsev residual = {theorems['kadomtsev_identity_residual']}")
    kd = theorems["kadomtsev_decomp_IPB98_to_ITPA20IL"]
    print(f"Kadomtsev Decomp (IPB98->ITPA20-IL): total dR={kd['total_Delta_alpha_R']:+.3f} = 2dn({kd['from_2_Delta_alpha_n']:+.3f}) + 5/4dB({kd['from_5_4_Delta_alpha_B']:+.3f}) + 1/4dI({kd['from_1_4_Delta_alpha_I']:+.3f}) + 3/4dP({kd['from_3_4_Delta_alpha_P']:+.3f}) + dim_res({kd['Delta_dim_residual']:+.3f})")
    print(f"ITPA20 benchmark:    a0={b_itpa20['alpha0']:.4f} R={b_itpa20['beta']['RGEO']:.3f} I={b_itpa20['beta']['IP']:.3f} ITER={b_itpa20['tau_ITER']:.2f}s")
    print(f"ITPA20-IL benchmark: a0={b_itpa20il['alpha0']:.4f} R={b_itpa20il['beta']['RGEO']:.3f} I={b_itpa20il['beta']['IP']:.3f} B={b_itpa20il['beta']['BT']:.3f} n={b_itpa20il['beta']['NEL']:.4f} P={b_itpa20il['beta']['PLTH']:.4f} ITER={b_itpa20il['tau_ITER']:.2f}s")
    print(f"NESEP audit: {nesep_audit['NESEP_non_null']} non-null -> {nesep_audit['NESEP_placeholder_zero']} placeholder 0.0 excluded -> {nesep_audit['NESEP_valid_positive']} valid ({nesep_audit['NESEP_valid_positive_by_tok']})")
    f1 = fwl_results["NESEP_gt0_ln_NESEP"]
    print(f"FWL identity max error (NESEP>0, N={f1['N']}): {f1['fwl_identity_max_err']:.1e}")
    r2_sep = ident_audit["lnR_between_device_R2"]["NESEP_gt0"]
    jk_il = ident_audit["STD5IL_tokamak_jackknife_SE"]
    print(f"alpha_R identifiability: R2(ln R ~ device)={100*r2_sep['R2_lnR_on_TOK']:.3f}% (sd collapse {r2_sep['sd_collapse_factor']:.1f}x); STD5-IL tokamak-jackknife SE={jk_il['STD5IL_base_jackknife_se_R']:.3f} ({jk_il['STD5IL_plus_metal_jackknife_se_R']:.3f} +metal)")
    print("Device-indicator refits on NESEP>0 (N=1,645, WLS):")
    for nm in ["base_no_indicators", "base_plus_lnNESEP", "AUGW_JETILW_indicators", "AUGW_JETILW_plus_lnNESEP", "JETILW_only_indicator", "JETILW_only_plus_lnNESEP"]:
        d_i = ident_audit["NESEP_gt0_device_indicator_refits_WLS"][nm]
        g_s = f", gamma_NESEP={d_i['gamma_ln_NESEP']:+.4f}+/-{d_i['se_cluster_ln_NESEP']:.4f}" if "gamma_ln_NESEP" in d_i else ""
        print(f"  {nm:26s}: alpha_R={d_i['alpha_R']:+.3f}+/-{d_i['se_cluster_R']:.3f}, alpha_n={d_i['alpha_n']:+.3f}, alpha_I={d_i['alpha_I']:+.3f}{g_s}")
    print("Within-device matched NESEP pairs (B=2000 dyadic shot bootstrap + continuous curvature b1):")
    for tok, d in matched["within_device_nesep"].items():
        print(f"  {tok:6s}: N={d['N_matched_pairs']:4d}, all={d['slope_dlnH20_dlnfsep']:+.3f} {[round(x,3) for x in d['slope_ci95']]} | lo({d['N_low_regime_pairs']:4d})={d['slope_low_regime']:+.3f} {[round(x,3) for x in d['slope_low_ci95']]} | hi({d['N_high_regime_pairs']:4d})={d['slope_high_regime']:+.3f} {[round(x,3) for x in d['slope_high_ci95']]} | hi-lo={d['slope_high_minus_low']:+.3f} {[round(x,3) for x in d['slope_high_minus_low_ci95']]} | b1={d['quad_curvature_b1']:+.3f} {[round(x,3) for x in d['quad_curvature_b1_ci95']]}")
    print("Strictly TYPE-I ELM matched pairs & Disjoint 1-to-1 shot check:")
    for tok in ["AUG", "AUGW", "JETILW"]:
        dt = matched["within_device_typeI_only"][tok]
        dj = matched["within_device_jackknife_and_disjoint"][tok]
        print(f"  {tok:6s}: Type-I all={dt['slope_dlnH20_dlnfsep']:+.3f}, hi-lo={dt['slope_high_minus_low']:+.3f} {[round(x,3) for x in dt['slope_high_minus_low_ci95']]}, b1={dt['quad_curvature_b1']:+.3f} | Disjoint(N={dj['disjoint_1to1_N_pairs']:3d}) all={dj['disjoint_1to1_all_slope']:+.3f}+/-{dj['disjoint_1to1_all_se']:.3f}, hi-lo t={dj['disjoint_1to1_high_minus_low_t']:+.2f}")
    na = matched["ne0_nel_adjustment"]
    up = na["unmatched_pooled_wall_ind"]
    ua = na["unmatched_by_device"]["AUG"]
    uj = na["unmatched_by_device"]["JETILW"]
    ma = na["matched_pairs_with_NE0"]["AUG"]
    mas = na["matched_pairs_with_NE0"]["AUG_same_campaign"]
    mac = na["matched_pairs_with_NE0"]["AUG_allC"]
    mj = na["matched_pairs_with_NE0"]["JETILW"]
    print(
        f"n_e0/n_bar-adjusted separatrix-density slopes (before -> after): "
        f"unmatched pooled (N={na['N']}): {up['slope_before_ne0_nel_adj']:+.3f} -> {up['slope_after_ne0_nel_adj']:+.3f} "
        f"(AUG {ua['slope_before_ne0_nel_adj']:+.3f} -> {ua['slope_after_ne0_nel_adj']:+.3f}, "
        f"JETILW {uj['slope_before_ne0_nel_adj']:+.3f} -> {uj['slope_after_ne0_nel_adj']:+.3f}) | "
        f"matched AUG all (N={ma['N_pairs_with_NE0']}): {ma['slope_before_ne0_nel_adj']:+.3f} -> {ma['slope_after_ne0_nel_adj']:+.3f}, "
        f"AUG same-camp (N={mas['N_pairs_with_NE0']}): {mas['slope_before_ne0_nel_adj']:+.3f} -> {mas['slope_after_ne0_nel_adj']:+.3f}, "
        f"AUG all-C (N={mac['N_pairs_with_NE0']}): {mac['slope_before_ne0_nel_adj']:+.3f} -> {mac['slope_after_ne0_nel_adj']:+.3f}, "
        f"JETILW (N={mj['N_pairs_with_NE0']}): {mj['slope_before_ne0_nel_adj']:+.3f} -> {mj['slope_after_ne0_nel_adj']:+.3f}"
    )
    print(f"Full STD5-IL + centered quad(f_GW) + metal: RMSE {sol_proxy['full_STD5IL_centered_quad_metal']['rmse_short']:.4f} -> {sol_proxy['full_STD5IL_centered_quad_metal']['rmse_ext']:.4f}")
    print(f"Saved full output to {OUT_JSON}")


if __name__ == "__main__":
    main()
