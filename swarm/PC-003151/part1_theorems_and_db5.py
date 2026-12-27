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

    return {
        "kadomtsev_identity_residual": int(kad_residual),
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
    for tok in ["AUG", "AUGW", "JETILW"]:
        g = mil[(mil["TOK"] == tok) & mil["f_sep_GW"].notna()].reset_index(drop=True)
        Z = np.column_stack([np.log(np.abs(g[c].values)) for c in match_cols])
        # Compute pairwise max|dlnX|
        D_inf = np.max(np.abs(Z[:, None, :] - Z[None, :, :]), axis=2)
        fsep = g["f_sep_GW"].values
        h20 = g["H20"].values
        tau = g["TAUTH"].values
        shots = g["SHOT"].values
        # Pairs from DIFFERENT shots with max|dlnX| <= 0.12 and |ln(fsep_j/fsep_i)| >= 0.25
        ii, jj = np.where(np.triu(D_inf <= 0.12, k=1))
        diff_shot = shots[ii] != shots[jj]
        ii, jj = ii[diff_shot], jj[diff_shot]
        # Orient so fsep[jj] > fsep[ii]
        swap = fsep[ii] > fsep[jj]
        i0 = np.where(swap, jj, ii)
        j0 = np.where(swap, ii, jj)
        dln_f = np.log(fsep[j0] / fsep[i0])
        keep = dln_f >= 0.25
        i0, j0, dln_f = i0[keep], j0[keep], dln_f[keep]
        dln_h = np.log(h20[j0] / h20[i0])
        dln_t = np.log(tau[j0] / tau[i0])
        # Through-origin OLS slope: dy = beta * dx (exact within-pair estimator!)
        slp_h = float(np.sum(dln_f * dln_h) / np.sum(dln_f**2))
        slp_t = float(np.sum(dln_f * dln_t) / np.sum(dln_f**2))

        # Split matched pairs strictly by whether both points lie in low (<0.10) vs high (>=0.10) f_sep,GW regime
        low_m = (fsep[j0] < 0.10)
        high_m = (fsep[i0] >= 0.10)
        # Proper two-way dyadic shot-cluster bootstrap over unique shots (Cameron-Gelbach-Miller dyadic resampling)
        uniq_sh = np.unique(shots)
        bs = []
        for _ in range(500):
            counts = pd.Series(rng.choice(uniq_sh, size=len(uniq_sh), replace=True)).value_counts()
            wi = pd.Series(shots[i0]).map(counts).fillna(0).values
            wj = pd.Series(shots[j0]).map(counts).fillna(0).values
            w_dyad = wi * wj
            if np.sum(w_dyad * dln_f**2) > 0:
                bs.append(float(np.sum(w_dyad * dln_f * dln_h) / np.sum(w_dyad * dln_f**2)))

        out["within_device_nesep"][tok] = {
            "N_matched_pairs": int(len(i0)),
            "unique_shots_involved": int(len(np.unique(np.concatenate([shots[i0], shots[j0]])))),
            "slope_dlnH20_dlnfsep": slp_h,
            "slope_dlnTAUTH_dlnfsep": slp_t,
            "slope_ci95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            "median_ratio_H20": float(np.median(h20[j0] / h20[i0])),
            "median_ratio_fsep": float(np.median(fsep[j0] / fsep[i0])),
            "N_low_regime_pairs": int(low_m.sum()),
            "slope_low_regime": float(np.sum(dln_f[low_m] * dln_h[low_m]) / np.sum(dln_f[low_m]**2)) if low_m.sum() >= 10 else None,
            "N_high_regime_pairs": int(high_m.sum()),
            "slope_high_regime": float(np.sum(dln_f[high_m] * dln_h[high_m]) / np.sum(dln_f[high_m]**2)) if high_m.sum() >= 10 else None,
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

    # Core density peaking mediation on N = 1,078 (AUG + AUGW + JETILW with both NESEP>0 and ne_peak finite)
    sub_pk = sub[sub["ne_peak"].notna()].copy()
    x_f = np.log(sub_pk["f_sep_GW"].values)
    x_p = np.log(sub_pk["ne_peak"].values)
    y_h = np.log(sub_pk["H20"].values)
    is_w = (sub_pk["TOK"] != "AUG").astype(float).values
    # Controlling for wall indicator is_w:
    # Total effect: y_h ~ 1 + is_w + x_f
    b_tot = np.linalg.lstsq(np.column_stack([np.ones(len(x_f)), is_w, x_f]), y_h, rcond=None)[0]
    # Direct effect controlling for peaking: y_h ~ 1 + is_w + x_f + x_p
    b_dir = np.linalg.lstsq(np.column_stack([np.ones(len(x_f)), is_w, x_f, x_p]), y_h, rcond=None)[0]
    # Path a: x_p ~ 1 + is_w + x_f
    b_a = np.linalg.lstsq(np.column_stack([np.ones(len(x_f)), is_w, x_f]), x_p, rcond=None)[0]
    indirect = float(b_a[2] * b_dir[3])
    # Per-device mediation check for AUG (N=815) and JETILW (N=237)
    per_tok_med = {}
    for tk in ["AUG", "JETILW"]:
        gt = sub_pk[sub_pk["TOK"] == tk]
        xf_t, xp_t, yh_t = np.log(gt["f_sep_GW"].values), np.log(gt["ne_peak"].values), np.log(gt["H20"].values)
        bt_ = np.linalg.lstsq(np.column_stack([np.ones(len(xf_t)), xf_t]), yh_t, rcond=None)[0]
        bd_ = np.linalg.lstsq(np.column_stack([np.ones(len(xf_t)), xf_t, xp_t]), yh_t, rcond=None)[0]
        ba_ = np.linalg.lstsq(np.column_stack([np.ones(len(xf_t)), xf_t]), xp_t, rcond=None)[0]
        ind_t = float(ba_[1] * bd_[2])
        per_tok_med[tk] = {
            "N": int(len(gt)),
            "total": float(bt_[1]),
            "direct_edge": float(bd_[1]),
            "indirect_peaking": ind_t,
            "core_share_frac": float(ind_t / bt_[1]),
            "edge_share_frac": float(bd_[1] / bt_[1]),
        }
    out["peaking_mediation"] = {
        "N": int(len(sub_pk)),
        "tok_counts": sub_pk["TOK"].value_counts().to_dict(),
        "total_slope_fsepGW": float(b_tot[2]),
        "direct_edge_pedestal_slope": float(b_dir[2]),
        "peaking_coeff_in_H20": float(b_dir[3]),
        "dln_peak_dln_fsepGW": float(b_a[2]),
        "indirect_via_core_peaking": indirect,
        "core_peaking_share_frac": float(indirect / b_tot[2]),
        "edge_pedestal_share_frac": float(b_dir[2] / b_tot[2]),
        "by_device": per_tok_med,
    }
    return out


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

    # 10. Per-tokamak summary table
    tok_summary = mil.groupby("TOK").agg(
        N=("TAUTH", "count"),
        N_shots=("SHOT", "nunique"),
        RGEO_med=("RGEO", "median"),
        H98_med=("H98", "median"),
        H20_med=("H20", "median"),
        f_GW_med=("f_GW", "median"),
        f_sep_GW_med=("f_sep_GW", "median"),
        nu_star_med=("nu_star", "median"),
        ne_peak_med=("ne_peak", "median"),
    ).round(4).to_dict(orient="index")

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
        "tokamak_summary": tok_summary,
    }

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)

    # Print crisp executive verification summary
    print("=== PART 1 COMPLETE: KEY VERIFIED NUMBERS ===")
    print(f"Theorem 1 Kadomtsev residual = {theorems['kadomtsev_identity_residual']}")
    kd = theorems["kadomtsev_decomp_IPB98_to_ITPA20IL"]
    print(f"Kadomtsev Decomp (IPB98->ITPA20-IL): total dR={kd['total_Delta_alpha_R']:+.3f} = 2dn({kd['from_2_Delta_alpha_n']:+.3f}) + 5/4dB({kd['from_5_4_Delta_alpha_B']:+.3f}) + 1/4dI({kd['from_1_4_Delta_alpha_I']:+.3f}) + 3/4dP({kd['from_3_4_Delta_alpha_P']:+.3f}) + dim_res({kd['Delta_dim_residual']:+.3f})")
    print(f"ITPA20 benchmark:    a0={b_itpa20['alpha0']:.4f} R={b_itpa20['beta']['RGEO']:.3f} I={b_itpa20['beta']['IP']:.3f} ITER={b_itpa20['tau_ITER']:.2f}s")
    print(f"ITPA20-IL benchmark: a0={b_itpa20il['alpha0']:.4f} R={b_itpa20il['beta']['RGEO']:.3f} I={b_itpa20il['beta']['IP']:.3f} B={b_itpa20il['beta']['BT']:.3f} n={b_itpa20il['beta']['NEL']:.4f} P={b_itpa20il['beta']['PLTH']:.4f} ITER={b_itpa20il['tau_ITER']:.2f}s")
    print(f"NESEP audit: {nesep_audit['NESEP_non_null']} non-null -> {nesep_audit['NESEP_placeholder_zero']} placeholder 0.0 excluded -> {nesep_audit['NESEP_valid_positive']} valid ({nesep_audit['NESEP_valid_positive_by_tok']})")
    f1 = fwl_results["NESEP_gt0_ln_NESEP"]
    f2 = fwl_results["NESEP_gt0_ln_fsepGW"]
    print(f"FWL NESEP>0 (N={f1['N']}, err={f1['fwl_identity_max_err']:.1e}): gamma_NESEP={f1['gamma']['ln_NESEP']:.4f} +/- {f1['gamma_se_cluster']['ln_NESEP']:.4f} (shot-clustered SE); alpha_R: {f1['short_beta']['RGEO']:.3f} -> {f1['ext_beta']['RGEO']:.3f} (ln NESEP) -> {f2['ext_beta']['RGEO']:.3f} (ln f_sep,GW); alpha_n: {f1['short_beta']['NEL']:.3f} -> {f1['ext_beta']['NEL']:.3f}")
    print(f"Bootstrap 95% CI on NESEP>0 alpha_R: short={boot_nesep_short['RGEO']['ci95']} -> +lnNESEP={boot_nesep_ext['RGEO']['ci95']} -> +lnfsepGW={boot_fsep_ext['RGEO']['ci95']}")
    print("Within-device matched NESEP pairs:")
    for tok, d in matched["within_device_nesep"].items():
        print(f"  {tok:6s}: N_pairs={d['N_matched_pairs']:5d}, slope_H20={d['slope_dlnH20_dlnfsep']:+.3f} CI95={[round(x,3) for x in d['slope_ci95']]}, low_reg={d['slope_low_regime']}, high_reg={d['slope_high_regime']}")
    pm = matched["peaking_mediation"]
    print(f"Core peaking mediation (N={pm['N']}): total={pm['total_slope_fsepGW']:+.3f} = core_peaking({pm['indirect_via_core_peaking']:+.3f}, {100*pm['core_peaking_share_frac']:.1f}%) + edge/pedestal({pm['direct_edge_pedestal_slope']:+.3f}, {100*pm['edge_pedestal_share_frac']:.1f}%)")
    print(f"SOL proxy 5-fold shot-CV (N={sol_proxy['sol_proxy_train_N']}): RMSE={sol_proxy['sol_proxy_5fold_shot_CV_rmse']:.3f}, R2={sol_proxy['sol_proxy_5fold_shot_CV_r2']:.3f}, within 1.5x={100*sol_proxy['sol_proxy_within_factor_1p5']:.1f}%")
    print(f"Full STD5-IL + hinge(f_GW>0.55) + metal: RMSE {sol_proxy['full_STD5IL_nonlinear_hinge_metal']['rmse_short']:.4f} -> {sol_proxy['full_STD5IL_nonlinear_hinge_metal']['rmse_ext']:.4f}, alpha_R {sol_proxy['full_STD5IL_nonlinear_hinge_metal']['alpha_R_short']:.3f} -> {sol_proxy['full_STD5IL_nonlinear_hinge_metal']['alpha_R_ext']:.3f}, alpha_n {sol_proxy['full_STD5IL_nonlinear_hinge_metal']['alpha_n_short']:.3f} -> {sol_proxy['full_STD5IL_nonlinear_hinge_metal']['alpha_n_ext']:.3f}")
    print(f"Saved full output to {OUT_JSON}")


if __name__ == "__main__":
    main()
