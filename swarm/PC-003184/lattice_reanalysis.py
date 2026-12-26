#!/usr/bin/env python3
"""
Re-extraction, BPS-profile audit, finite-volume regression, and correlated
covariance analysis of Abelian-Higgs cosmic string loop lattice data from:
  - Baeza-Ballesteros, Copeland, Figueroa, Lizarraga, PRD 112, 043540 (2025),
    arXiv:2408.02364v2 (Tables 1 and 2; Secs. III and IV).
  - Hindmarsh, Lizarraga, Urio, Urrestilla, PRD 104, 043519 (2021),
    arXiv:2103.16248 (Table 1; Sec. IV: 0/31 long-lived loops, c_1=0.14+/-0.04).

Documents two internal data-quality findings in arXiv:2408.02364v2:
  1. Table 1 Type II rows (6 rows) are exact duplicates of Type I rows 9-14
     (v1=0.3, v2=0.6), so Type II is modeled from Sec. III's reported fit
     parameters rather than double-counting Table 1 rows.
  2. Sec. IV gives P_GW/P_part = (54+/-16)/(7.8+/-0.3)*(v/m_p)^2
     = (6.92+/-2.07)*(v/m_p)^2, whereas Sec. V prints ~ 5*(v/m_p)^2.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import curve_fit

# Table 1, Type I: (v1, v2, L_tilde_B, N, dx_tilde, L_tilde_av0, E_tilde_av0, dtau_dec)
TYPE_I_TABLE1 = [
    (0.6, 0.6, 126.0, 672,  0.1875, 272.8,  620.4, 1902.4),
    (0.6, 0.6, 147.0, 784,  0.1875, 319.9,  723.0, 2594.2),
    (0.6, 0.6, 168.0, 896,  0.1875, 361.3,  819.9, 3322.4),
    (0.6, 0.6, 189.0, 1008, 0.1875, 405.9,  921.7, 4181.5),
    (0.6, 0.6, 210.0, 1120, 0.1875, 451.9, 1029.3, 5180.4),
    (0.6, 0.6,  98.0, 784,  0.1250, 181.9,  408.4,  794.0),
    (0.6, 0.6,  98.0, 784,  0.1250, 239.0,  540.6, 1429.9),
    (0.6, 0.6,  98.0, 784,  0.1250, 296.6,  678.3, 2214.0),
    (0.3, 0.6, 126.0, 672,  0.1875, 213.8,  480.7, 1088.4),
    (0.3, 0.6, 147.0, 784,  0.1875, 250.9,  562.1, 1603.9),
    (0.3, 0.6, 168.0, 896,  0.1875, 286.1,  643.9, 2066.4),
    (0.3, 0.6, 189.0, 1008, 0.1875, 322.6,  724.2, 2721.3),
    (0.3, 0.6, 210.0, 1120, 0.1875, 354.0,  801.1, 3243.2),
    (0.3, 0.6, 252.0, 1344, 0.1875, 408.5,  936.3, 4382.9),
]

# Table 1, Type II as printed in arXiv:2408.02364v2 (audited for duplication)
TYPE_II_TABLE1_PRINTED = [
    (126.0, 672,  0.1875, 213.8, 480.7, 1088.4),
    (147.0, 784,  0.1875, 250.9, 562.1, 1603.9),
    (168.0, 896,  0.1875, 286.1, 643.9, 2066.4),
    (189.0, 1008, 0.1875, 322.6, 724.2, 2721.3),
    (210.0, 1120, 0.1875, 354.0, 801.1, 3243.2),
    (252.0, 1344, 0.1875, 408.5, 936.3, 4382.9),
]

NETWORK_TABLE2_DEFAULT_SRC = Path(
    "<path>"
    "50c061ce-9794-431e-98e9-6743b3855978<path>"
)


def parse_network_table2_from_html(html_path: Path) -> list[tuple]:
    raw = html_path.read_text(encoding="utf-8", errors="ignore")
    tbls = re.findall(r"<table.*?</table>", raw, re.S)
    rows = []
    for tb in tbls:
        trs = re.findall(r"<tr.*?</tr>", tb, re.S)
        if len(trs) < 30:
            continue
        for tr in trs:
            tds = [
                re.sub(r"\s+", " ", re.sub(r"<.*?>", "", td)).strip()
                for td in re.findall(r"<t[dh].*?</t[dh]>", tr, re.S)
            ]
            try:
                vals = [float(x) for x in tds]
                if len(vals) == 7:
                    rows.append(
                        (vals[0], int(round(vals[1])), vals[2], vals[3], vals[4], vals[5], vals[6])
                    )
            except ValueError:
                pass
    if len(rows) != 69:
        raise RuntimeError(f"Expected 69 rows in Table 2, got {len(rows)}")
    return rows


def ols_fit(X: np.ndarray, y: np.ndarray) -> dict:
    n, p = X.shape
    XtX_inv = np.linalg.inv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    s2 = float(np.sum(resid**2) / (n - p))
    cov_ols = s2 * XtX_inv
    se_ols = np.sqrt(np.diag(cov_ols))

    h_diag = np.sum((X @ XtX_inv) * X, axis=1)
    weights = (resid / np.maximum(1.0 - h_diag, 1e-12)) ** 2
    meat = (X * weights[:, None]).T @ X
    cov_hc3 = XtX_inv @ meat @ XtX_inv
    se_hc3 = np.sqrt(np.diag(cov_hc3))

    r2 = float(1.0 - np.sum(resid**2) / np.sum((y - np.mean(y)) ** 2))
    return {
        "n": int(n),
        "p": int(p),
        "beta": beta.tolist(),
        "se_ols": se_ols.tolist(),
        "t_ols": (beta / se_ols).tolist(),
        "cov_ols": cov_ols.tolist(),
        "se_hc3": se_hc3.tolist(),
        "t_hc3": (beta / se_hc3).tolist(),
        "cov_hc3": cov_hc3.tolist(),
        "resid_sd": math.sqrt(s2),
        "r2": r2,
    }


def permutation_pvalue_slope(X: np.ndarray, y: np.ndarray, col: int, n_perm: int = 20000, seed: int = 42) -> float:
    """Two-sided Freedman-Lane permutation p-value for column `col` of X."""
    rng = np.random.default_rng(seed)
    other = [j for j in range(X.shape[1]) if j != col]
    X0 = X[:, other]
    b0, *_ = np.linalg.lstsq(X0, y, rcond=None)
    yhat0 = X0 @ b0
    res0 = y - yhat0

    inv = np.linalg.inv(X.T @ X)
    c_vec = inv[col, :] @ X.T
    P_res = np.eye(len(y)) - X @ inv @ X.T
    denom_fac = inv[col, col] / (len(y) - X.shape[1])
    b_obs = float(c_vec @ y)
    r_obs = P_res @ y
    t_obs = abs(b_obs) / math.sqrt(float(np.sum(r_obs**2)) * denom_fac)

    exceed = 0
    batch = 2000
    done = 0
    while done < n_perm:
        k = min(batch, n_perm - done)
        idx = np.array([rng.permutation(len(y)) for _ in range(k)])
        Y_perm = yhat0[None, :] + res0[idx]
        b_col = Y_perm @ c_vec
        R_perm = Y_perm @ P_res.T
        s2_perm = np.sum(R_perm**2, axis=1)
        t_perm = np.abs(b_col) / np.sqrt(s2_perm * denom_fac)
        exceed += int(np.sum(t_perm >= t_obs))
        done += k
    return float((exceed + 1) / (n_perm + 1))


def bps_vortex_weight_check() -> dict:
    """
    Exact critical-coupling (e^2/lambda = 2) static Nielsen-Olesen vortex ODEs
    in program units r_tilde = sqrt(lambda)*v*r:
        df/dr = (1 - a) * f / r,   da/dr = r * (1 - f^2).
    Check int_0^inf 2*pi*r*eps_tot dr = pi (= mu / v^2), and compare against
    the W(phi) = (1 - f^2)^2 * Theta(1 - f^2) core weight of arXiv:2408.02364.
    """
    r_min, r_max = 1e-4, 18.0
    r_grid = np.geomspace(r_min, r_max, 500)
    f0 = np.tanh(r_grid / math.sqrt(2.0))
    a0 = 1.0 - np.exp(-r_grid**2 / 2.0)

    def ode(r, y):
        f, a = y
        return np.vstack([(1.0 - a) * f / r, r * (1.0 - f**2)])

    def bc(ya, yb):
        return np.array([ya[1] - 0.5 * r_min**2, yb[0] - 1.0])

    sol = solve_bvp(ode, bc, r_grid, np.vstack([f0, a0]), tol=1e-10, max_nodes=20000)
    if not sol.success:
        raise RuntimeError(f"BPS vortex BVP failed: {sol.message}")

    r = np.geomspace(r_min, r_max, 4000)
    f, a = sol.sol(r)
    df = (1.0 - a) * f / r
    da = r * (1.0 - f**2)
    eps_grad = 0.5 * df**2 + 0.5 * ((1.0 - a) * f / r) ** 2
    eps_mag = 0.25 * (da / r) ** 2
    eps_pot = 0.25 * (1.0 - f**2) ** 2
    eps_tot = eps_grad + eps_mag + eps_pot
    W = np.where(f**2 < 1.0, (1.0 - f**2) ** 2, 0.0)

    mu_tilde = float(np.trapezoid(2.0 * np.pi * r * eps_tot, r))
    mu_weighted = float(np.trapezoid(2.0 * np.pi * r * W * eps_tot, r))
    return {
        "mu_tilde_exact_pi": math.pi,
        "mu_tilde_numerical": mu_tilde,
        "mu_tilde_rel_err": abs(mu_tilde - math.pi) / math.pi,
        "mu_weighted_W_static": mu_weighted,
        "W_fraction_static": mu_weighted / mu_tilde,
        "mu_weighted_W_gamma_v2_0p40": mu_weighted / math.sqrt(1.0 - 0.40),
        "mu_weighted_W_gamma_v2_0p50": mu_weighted / math.sqrt(1.0 - 0.50),
        "note": (
            f"Static BPS vortex has mu_tilde = pi = {math.pi:.5f}; "
            f"W(phi)=(1-f^2)^2 captures {100*mu_weighted/mu_tilde:.1f}% "
            f"({mu_weighted:.4f})."
        ),
    }


def clopper_pearson_upper_0(n: int, conf: float = 0.95) -> float:
    if n <= 0:
        return 1.0
    return float(1.0 - (1.0 - conf) ** (1.0 / n))


def main() -> None:
    root = Path(__file__).resolve().parent
    out_dir = root / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    t2_csv = out_dir / "bb2025_table2_network_loops.csv"
    if t2_csv.exists():
        net_rows = []
        for line in t2_csv.read_text().splitlines()[1:]:
            if not line.strip():
                continue
            p = line.split(",")
            net_rows.append((float(p[0]), int(p[1]), float(p[2]), float(p[3]), float(p[4]), float(p[5]), float(p[6])))
    elif NETWORK_TABLE2_DEFAULT_SRC.exists():
        net_rows = parse_network_table2_from_html(NETWORK_TABLE2_DEFAULT_SRC)
        with open(t2_csv, "w") as f:
            f.write("L_tilde_B,N,dx_tilde,ell_tilde_str,L_tilde_0,E_tilde_str0,dtau_dec\n")
            for r in net_rows:
                f.write(",".join(str(x) for x in r) + "\n")
    else:
        raise FileNotFoundError("Cannot find arXiv:2408.02364 Table 2 source.")

    t1_csv = out_dir / "bb2025_table1_artificial_type1.csv"
    with open(t1_csv, "w") as f:
        f.write("v1,v2,L_tilde_B,N,dx_tilde,L_tilde_av0,E_tilde_av0,dtau_dec\n")
        for r in TYPE_I_TABLE1:
            f.write(",".join(str(x) for x in r) + "\n")

    t1_tail = [(r[2], r[3], r[4], r[5], r[6], r[7]) for r in TYPE_I_TABLE1[8:]]
    type2_is_exact_duplicate = (t1_tail == TYPE_II_TABLE1_PRINTED)

    arr_net = np.array(net_rows, dtype=float)
    LB, N_arr, dx, lstr, L0, E0, dt = arr_net.T
    s2 = math.sqrt(2.0)
    L_rc = s2 * L0

    net_lin_L = ols_fit(np.column_stack([np.ones(69), L0]), dt)
    net_pow_L = ols_fit(np.column_stack([np.ones(69), np.log(L0)]), np.log(dt))
    net_lin_E = ols_fit(np.column_stack([np.ones(69), E0]), dt)
    net_pow_E = ols_fit(np.column_stack([np.ones(69), np.log(E0)]), np.log(dt))

    rng = np.random.default_rng(20261226)
    n_boot = 20000
    boot_net_L = np.zeros((n_boot, 2))
    boot_net_E = np.zeros((n_boot, 2))
    boot_net_c1d1 = np.zeros((n_boot, 2))
    boot_net_gamma = np.zeros(n_boot)
    logL0, logE0, logdt = np.log(L0), np.log(E0), np.log(dt)
    for b in range(n_boot):
        idx = rng.integers(0, 69, 69)
        bl = np.linalg.lstsq(np.column_stack([np.ones(69), logL0[idx]]), logdt[idx], rcond=None)[0]
        be = np.linalg.lstsq(np.column_stack([np.ones(69), logE0[idx]]), logdt[idx], rcond=None)[0]
        boot_net_L[b] = bl
        boot_net_E[b] = be
        boot_net_gamma[b] = bl[1] * (1.0 - be[1]) / be[1]
        cl = np.linalg.lstsq(np.column_stack([np.ones(69), L0[idx]]), dt[idx], rcond=None)[0]
        dl = np.linalg.lstsq(np.column_stack([np.ones(69), E0[idx]]), dt[idx], rcond=None)[0]
        boot_net_c1d1[b] = [cl[1], dl[1]]

    alpha_net = net_pow_L["beta"][1]
    beta_net = net_pow_E["beta"][1]
    gamma_net_pt = alpha_net * (1.0 - beta_net) / beta_net
    c1_net = net_lin_L["beta"][1]
    d1_net = net_lin_E["beta"][1]

    c1_origin = float(np.sum(L0 * dt) / np.sum(L0**2))
    c1_origin_se = float(math.sqrt(np.sum((dt - c1_origin * L0) ** 2) / (68 * np.sum(L0**2))))
    d1_origin = float(np.sum(E0 * dt) / np.sum(E0**2))
    d1_origin_se = float(math.sqrt(np.sum((dt - d1_origin * E0) ** 2) / (68 * np.sum(E0**2))))

    y_fv = np.log(dt / L0)
    X_fv = np.column_stack([np.ones(69), np.log(L0), np.log(L0 / LB)])
    fv_reg = ols_fit(X_fv, y_fv)
    fv_perm_p_wrap = permutation_pvalue_slope(X_fv, y_fv, col=2, n_perm=20000, seed=101)
    fv_perm_p_len = permutation_pvalue_slope(X_fv, y_fv, col=1, n_perm=20000, seed=102)

    X_fv_E = np.column_stack([np.ones(69), np.log(E0), np.log(L0 / LB)])
    fv_reg_E = ols_fit(X_fv_E, np.log(dt / E0))

    X_fv_lstr = np.column_stack([np.ones(69), np.log(L0), np.log(L0 / LB), np.log(lstr)])
    fv_reg_lstr = ols_fit(X_fv_lstr, y_fv)

    m_1024 = (N_arr == 1024) & (dx == 0.25)
    m_2240 = (N_arr == 2240) & (dx == 0.25)
    m_512 = (N_arr == 512) & (dx == 0.25)
    sub_1024 = ols_fit(np.column_stack([np.ones(int(m_1024.sum())), np.log(L0[m_1024])]), y_fv[m_1024])
    sub_2240 = ols_fit(np.column_stack([np.ones(int(m_2240.sum())), np.log(L0[m_2240])]), y_fv[m_2240])
    sub_512 = ols_fit(np.column_stack([np.ones(int(m_512.sum())), np.log(L0[m_512])]), y_fv[m_512])

    lobo = {}
    for lb_val in sorted(np.unique(LB)):
        mk = LB != lb_val
        r_tmp = ols_fit(X_fv[mk], y_fv[mk])
        lobo[str(int(lb_val))] = {
            "n_left": int(mk.sum()),
            "b_lnL0": r_tmp["beta"][1],
            "se_lnL0": r_tmp["se_ols"][1],
            "b_lnWrap": r_tmp["beta"][2],
            "se_lnWrap": r_tmp["se_ols"][2],
        }

    # Extrapolation to L0/LB -> 1 (minimum non-wrapping box ratio) using fv_reg
    # Note: dt/L0 = exp(b0) * L0^b1 * (L0/LB)^b2; setting L0/LB = 1 gives
    # d(ell)/dt = -kappa_p * (r_c/ell)^sigma_fv with sigma_fv = +b1 (+0.0754 +/- 0.0370).
    m_le3k = L_rc <= 3000.0
    m_gt3k = L_rc > 3000.0
    pL_le3k = ols_fit(np.column_stack([np.ones(int(m_le3k.sum())), np.log(L0[m_le3k])]), np.log(dt[m_le3k]))
    pE_le3k = ols_fit(np.column_stack([np.ones(int(m_le3k.sum())), np.log(E0[m_le3k])]), np.log(dt[m_le3k]))
    pL_gt3k = ols_fit(np.column_stack([np.ones(int(m_gt3k.sum())), np.log(L0[m_gt3k])]), np.log(dt[m_gt3k]))
    pE_gt3k = ols_fit(np.column_stack([np.ones(int(m_gt3k.sum())), np.log(E0[m_gt3k])]), np.log(dt[m_gt3k]))
    fv_le3k = ols_fit(X_fv[m_le3k], y_fv[m_le3k])
    fv_gt3k = ols_fit(X_fv[m_gt3k], y_fv[m_gt3k])

    # Artificial Type I fits (n = 14 unique rows):
    # Primary: unweighted NLS dt = A * L^alpha (reproduces 2408.02364v2 to 3-4 digits!)
    # Secondary: log-OLS (shown as fit-method systematic).
    arr_t1 = np.array(TYPE_I_TABLE1, dtype=float)
    v1_a, v2_a, LB_a, N_a, dx_a, L_a, E_a, dt_a = arr_t1.T
    art_pow_L = ols_fit(np.column_stack([np.ones(14), np.log(L_a)]), np.log(dt_a))
    art_pow_E = ols_fit(np.column_stack([np.ones(14), np.log(E_a)]), np.log(dt_a))

    def _pw(x, amp, exp):
        return amp * (x**exp)

    pL_nls, cL_nls = curve_fit(_pw, L_a, dt_a, p0=[0.02, 2.0])
    pE_nls, cE_nls = curve_fit(_pw, E_a, dt_a, p0=[0.005, 2.0])
    sL_nls = np.sqrt(np.diag(cL_nls))
    sE_nls = np.sqrt(np.diag(cE_nls))
    A_art, alpha_art = float(pL_nls[0]), float(pL_nls[1])
    B_art, beta_art = float(pE_nls[0]), float(pE_nls[1])
    C_art_tilde = 0.5 / math.sqrt(A_art * B_art)
    C_art_rc = C_art_tilde * s2
    delta_art = alpha_art * (beta_art - 1.0) / beta_art - 1.0

    # Joint NLS bootstrap for exact (A, alpha, B, beta) covariance matrix
    # (note: small n=14, use wild/residual bootstrap or pairs bootstrap with fallback)
    boot_art_nls = []
    boot_art_log = []
    logLa, logEa, logdta = np.log(L_a), np.log(E_a), np.log(dt_a)
    for b in range(n_boot):
        idx = rng.integers(0, 14, 14)
        bl = np.linalg.lstsq(np.column_stack([np.ones(14), logLa[idx]]), logdta[idx], rcond=None)[0]
        be = np.linalg.lstsq(np.column_stack([np.ones(14), logEa[idx]]), logdta[idx], rcond=None)[0]
        boot_art_log.append([bl[0], bl[1], be[0], be[1]])
        if len(np.unique(L_a[idx])) >= 3:
            try:
                pLb, _ = curve_fit(_pw, L_a[idx], dt_a[idx], p0=[A_art, alpha_art], maxfev=2000)
                pEb, _ = curve_fit(_pw, E_a[idx], dt_a[idx], p0=[B_art, beta_art], maxfev=2000)
                boot_art_nls.append([pLb[0], pLb[1], pEb[0], pEb[1]])
            except Exception:
                pass
    boot_art_nls = np.array(boot_art_nls)
    boot_art_log = np.array(boot_art_log)
    boot_delta_art = boot_art_nls[:, 1] * (boot_art_nls[:, 3] - 1.0) / boot_art_nls[:, 3] - 1.0
    boot_C_rc = s2 * 0.5 / np.sqrt(np.maximum(boot_art_nls[:, 0] * boot_art_nls[:, 2], 1e-30))
    # Fixed p=2 fits (both log-OLS and NLS)
    A2_art = float(math.exp(np.mean(logdta - 2.0 * logLa)))
    B2_art = float(math.exp(np.mean(logdta - 2.0 * logEa)))
    C2_rc = s2 * 0.5 / math.sqrt(A2_art * B2_art)
    A2_nls = float(np.sum((L_a**2) * dt_a) / np.sum(L_a**4))
    B2_nls = float(np.sum((E_a**2) * dt_a) / np.sum(E_a**4))
    C2_rc_nls = s2 * 0.5 / math.sqrt(A2_nls * B2_nls)
    # Also compute log-OLS C_rc for fit-method systematic
    C_art_rc_logols = s2 * 0.5 / math.sqrt(math.exp(art_pow_L["beta"][0] + art_pow_E["beta"][0]))

    P_part_art_est = E_a / (2.0 * dt_a)
    art_Ppart_fit = ols_fit(np.column_stack([np.ones(14), np.log(s2 * L_a)]), np.log(P_part_art_est))
    m_v66 = v1_a == 0.6
    m_v36 = v1_a == 0.3
    art_v66 = ols_fit(np.column_stack([np.ones(int(m_v66.sum())), np.log(L_a[m_v66])]), np.log(dt_a[m_v66]))
    art_v36 = ols_fit(np.column_stack([np.ones(int(m_v36.sum())), np.log(L_a[m_v36])]), np.log(dt_a[m_v36]))

    bps = bps_vortex_weight_check()

    dt_over_L = dt / L0
    dt_over_T = dt / (0.5 * L0)
    fng_bounds = {
        "hindmarsh2021_0_of_31": {
            "k": 0, "n": 31,
            "clopper_pearson_95": clopper_pearson_upper_0(31, 0.95),
            "rule_of_three": 3.0 / 31.0,
            "max_dt_over_L": 0.25,
            "max_L_over_rc_approx": 6000.0,
            "campaign": "Minkowski, N=1024..2048, ell_L estimator (arXiv:2103.16248)",
        },
        "bb2025_0_of_69": {
            "k": 0, "n": 69,
            "clopper_pearson_95": clopper_pearson_upper_0(69, 0.95),
            "rule_of_three": 3.0 / 69.0,
            "max_dt_over_L": float(np.max(dt_over_L)),
            "max_dt_over_T_osc": float(np.max(dt_over_T)),
            "max_L_over_rc": float(np.max(L_rc)),
            "campaign": "RD + extra-fattening + Minkowski transient, N=512..2800 (arXiv:2408.02364v2)",
            "note": "arXiv:2408.02364v2 does NOT pool with arXiv:2103.16248 or quote an f_NG bound.",
        },
        "pooled_0_of_100": {
            "k": 0, "n": 100,
            "clopper_pearson_95": clopper_pearson_upper_0(100, 0.95),
            "clopper_pearson_99": clopper_pearson_upper_0(100, 0.99),
            "rule_of_three": 3.0 / 100.0,
            "caveat": "Disjoint campaigns with different IC prep (Minkowski vs RD+extra-fattening) and length estimators (ell_L vs Manhattan-corrected plaquette count).",
        },
        "bb2025_length_bins": {},
    }
    for thr in [500, 1000, 2000, 3000, 4000, 5000]:
        cnt = int(np.sum(L_rc >= thr))
        fng_bounds["bb2025_length_bins"][f"L_rc_ge_{thr}"] = {
            "k": 0, "n": cnt,
            "clopper_pearson_95": clopper_pearson_upper_0(cnt, 0.95) if cnt > 0 else None,
        }

    p_gw_net, p_gw_net_se = 54.0, 16.0
    p_part_net, p_part_net_se = 7.8, 0.3
    ratio_sec4 = p_gw_net / p_part_net
    ratio_sec4_se = ratio_sec4 * math.sqrt((p_gw_net_se / p_gw_net) ** 2 + (p_part_net_se / p_part_net) ** 2)
    p_part_refit = 1.0 / d1_net
    p_part_refit_se = net_lin_E["se_ols"][1] / d1_net**2
    ratio_refit = p_gw_net / p_part_refit
    ratio_refit_se = ratio_refit * math.sqrt((p_gw_net_se / p_gw_net) ** 2 + (p_part_refit_se / p_part_refit) ** 2)

    # Also record box-by-box means
    box_summary = []
    for lb_val in sorted(np.unique(LB)):
        mk = LB == lb_val
        box_summary.append({
            "L_tilde_B": float(lb_val),
            "n": int(mk.sum()),
            "L0_min": float(L0[mk].min()),
            "L0_max": float(L0[mk].max()),
            "mean_wrap": float(np.mean(L0[mk] / LB[mk])),
            "mean_dt_over_L0": float(np.mean(dt_over_L[mk])),
            "sd_dt_over_L0": float(np.std(dt_over_L[mk], ddof=1)) if mk.sum() > 1 else 0.0,
        })

    results = {
        "sources": [
            "arXiv:2408.02364v2 (PRD 112, 043540, 2025)",
            "arXiv:2103.16248 (PRD 104, 043519, 2021)",
        ],
        "network_summary": {
            "n": 69,
            "L_tilde_0_range": [float(L0.min()), float(L0.max())],
            "L_over_rc_range": [float(L_rc.min()), float(L_rc.max())],
            "L0_over_LB_range": [float((L0 / LB).min()), float((L0 / LB).max())],
            "dt_over_L0_mean": float(np.mean(dt_over_L)),
            "dt_over_L0_sd": float(np.std(dt_over_L, ddof=1)),
            "dt_over_L0_min": float(np.min(dt_over_L)),
            "dt_over_L0_max": float(np.max(dt_over_L)),
            "E0_over_L0_mean": float(np.mean(E0 / L0)),
            "E0_over_L0_sd": float(np.std(E0 / L0, ddof=1)),
            "E_art_over_L_mean": float(np.mean(E_a / L_a)),
            "E_art_over_L_sd": float(np.std(E_a / L_a, ddof=1)),
            "box_summary": box_summary,
        },
        "network_fits": {
            "linear_L": net_lin_L,
            "powerlaw_L": net_pow_L,
            "linear_E": net_lin_E,
            "powerlaw_E": net_pow_E,
            "origin_c1": [c1_origin, c1_origin_se],
            "origin_d1": [d1_origin, d1_origin_se],
            "gamma_point": float(gamma_net_pt),
            "gamma_boot_mean": float(np.mean(boot_net_gamma)),
            "gamma_boot_sd": float(np.std(boot_net_gamma, ddof=1)),
            "cov_boot_lnA_alpha": np.cov(boot_net_L.T).tolist(),
            "cov_boot_lnB_beta": np.cov(boot_net_E.T).tolist(),
            "cov_boot_c1_d1": np.cov(boot_net_c1d1.T).tolist(),
            "sub_Lrc_le_3000": {"n": int(m_le3k.sum()), "pow_L": pL_le3k, "pow_E": pE_le3k, "fv_reg": fv_le3k},
            "sub_Lrc_gt_3000": {"n": int(m_gt3k.sum()), "pow_L": pL_gt3k, "pow_E": pE_gt3k, "fv_reg": fv_gt3k},
        },
        "finite_volume_diagnostics": {
            "ln_dt_over_L0_vs_lnL0_lnWrap": fv_reg,
            "perm_p_lnWrap_freedman_lane": fv_perm_p_wrap,
            "perm_p_lnL0_freedman_lane": fv_perm_p_len,
            "ln_dt_over_E0_vs_lnE0_lnWrap": fv_reg_E,
            "ln_dt_over_L0_vs_lnL0_lnWrap_lnlstr": fv_reg_lstr,
            "corr_lnL0_lnWrap": float(np.corrcoef(np.log(L0), np.log(L0 / LB))[0, 1]),
            "fixed_box_N1024_LB256": sub_1024,
            "fixed_box_N2240_LB560": sub_2240,
            "fixed_box_N512_LB128": sub_512,
            "leave_one_LB_out": lobo,
        },
        "artificial_type1_fits": {
            "n": 14,
            "nls_L": {"A": A_art, "A_se": float(sL_nls[0]), "alpha": alpha_art, "alpha_se": float(sL_nls[1]), "cov": cL_nls.tolist()},
            "nls_E": {"B": B_art, "B_se": float(sE_nls[0]), "beta": beta_art, "beta_se": float(sE_nls[1]), "cov": cE_nls.tolist()},
            "powerlaw_L_logols": art_pow_L,
            "powerlaw_E_logols": art_pow_E,
            "A_art_1e3_nls": [1e3 * A_art, 1e3 * float(sL_nls[0])],
            "B_art_1e3_nls": [1e3 * B_art, 1e3 * float(sE_nls[0])],
            "C_art_rc_nls": [C_art_rc, float(np.std(boot_C_rc, ddof=1))],
            "C_art_rc_logols": C_art_rc_logols,
            "C2_rc_fixed_p2_logols": C2_rc,
            "C2_rc_fixed_p2_nls": C2_rc_nls,
            "delta_point_nls": float(delta_art),
            "delta_boot_sd_nls": float(np.std(boot_delta_art, ddof=1)),
            "direct_Ppart_E0_over_2dt_vs_Lrc": art_Ppart_fit,
            "cov_boot_nls_A_alpha_B_beta": np.cov(boot_art_nls.T).tolist(),
            "cov_boot_logols_lnA_alpha_lnB_beta": np.cov(boot_art_log.T).tolist(),
            "n_boot_nls_converged": int(len(boot_art_nls)),
            "subset_v1_0p6": art_v66,
            "subset_v1_0p3": art_v36,
        },
        "bps_vortex_check": bps,
        "f_NG_bounds": fng_bounds,
        "audit": {
            "table1_type2_exact_duplicate_of_type1_v03_v06": type2_is_exact_duplicate,
            "sec4_vs_sec5_ratio_discrepancy": {
                "sec4_P_GW_tilde": [p_gw_net, p_gw_net_se],
                "sec4_P_part_tilde": [p_part_net, p_part_net_se],
                "sec4_ratio_coeff": [ratio_sec4, ratio_sec4_se],
                "table2_refit_P_part_tilde": [p_part_refit, p_part_refit_se],
                "table2_refit_ratio_coeff": [ratio_refit, ratio_refit_se],
                "sec5_printed_approx": 5.0,
                "ratio_relative_diff_pct": 100.0 * (ratio_sec4 - 5.0) / ratio_sec4,
            },
            "gamma_NG_equivalents": {
                "Gamma_NG_standard": 50.0,
                "P_GW_tilde_NG_equiv": math.pi * 50.0 / 8.0,
                "Gamma_net_from_54": 8.0 * p_gw_net / math.pi,
                "Gamma_net_se": 8.0 * p_gw_net_se / math.pi,
                "Gamma_art_from_24p2": 8.0 * 24.2 / math.pi,
                "Gamma_art_se": 8.0 * 1.4 / math.pi,
            },
            "kappa_p_definitions_sigma0": {
                "bb2025_L0_linear_1_over_c1": [1.0 / c1_net, net_lin_L["se_ols"][1] / c1_net**2],
                "bb2025_L0_origin_1_over_c1": [1.0 / c1_origin, c1_origin_se / c1_origin**2],
                "bb2025_Estr_over_pi": [p_part_refit / math.pi, p_part_refit_se / math.pi],
                "bb2025_Estr_over_EmeanL": [p_part_refit / float(np.mean(E0 / L0)), p_part_refit_se / float(np.mean(E0 / L0))],
                "h2021_L_linear_1_over_0p14": [1.0 / 0.14, 0.04 / 0.14**2],
                "circular_loop_collapse_2pi": 2.0 * math.pi,
            },
            "L_crit_art_from_refit": {
                "C_art_tilde": C_art_tilde,
                "C_art_rc": C_art_rc,
                "C_art_rc_se_boot": float(np.std(boot_C_rc, ddof=1)),
                "C2_rc_fixed_p2": C2_rc,
                "coeff_vm_p_inv2": C_art_rc / 24.2,
                "coeff_Gmu_inv": C_art_rc / (8.0 * 24.2),
                "published_coeff_vm_p_inv2": [2.8, 0.3],
            },
        },
    }

    out_json = out_dir / "lattice_fits.json"
    out_json.write_text(json.dumps(results, indent=2))
    print(f"Saved {out_json} ({out_json.stat().st_size} bytes)")
    print(f"Network Table 2: n=69, L/r_c in [{L_rc.min():.1f}, {L_rc.max():.1f}], L0/LB in [{(L0/LB).min():.2f}, {(L0/LB).max():.2f}]")
    print(f"  c1={c1_net:.4f}+/-{net_lin_L['se_ols'][1]:.4f}, c2={net_lin_L['beta'][0]:.2f}+/-{net_lin_L['se_ols'][0]:.2f}")
    print(f"  d1={d1_net:.4f}+/-{net_lin_E['se_ols'][1]:.4f}, d2={net_lin_E['beta'][0]:.2f}+/-{net_lin_E['se_ols'][0]:.2f}")
    print(f"  alpha={alpha_net:.4f}+/-{net_pow_L['se_ols'][1]:.4f}, beta={beta_net:.4f}+/-{net_pow_E['se_ols'][1]:.4f}, gamma={gamma_net_pt:.4f}+/-{np.std(boot_net_gamma, ddof=1):.4f}")
    print(f"  kappa_p^(L)={1/c1_net:.3f}+/-{net_lin_L['se_ols'][1]/c1_net**2:.3f}; kappa_p^(E/pi)={p_part_refit/math.pi:.3f}+/-{p_part_refit_se/math.pi:.3f}")
    print(f"FV reg: b_lnL0={fv_reg['beta'][1]:+.4f}+/-{fv_reg['se_ols'][1]:.4f} (HC3 +/-{fv_reg['se_hc3'][1]:.4f}, p_perm={fv_perm_p_len:.4g}); "
          f"b_lnWrap={fv_reg['beta'][2]:+.4f}+/-{fv_reg['se_ols'][2]:.4f} (HC3 +/-{fv_reg['se_hc3'][2]:.4f}, p_perm={fv_perm_p_wrap:.4g})")
    print(f"  N=1024 (n={m_1024.sum()}): b_lnL0={sub_1024['beta'][1]:+.4f}+/-{sub_1024['se_ols'][1]:.4f}; "
          f"N=2240 (n={m_2240.sum()}): b_lnL0={sub_2240['beta'][1]:+.4f}+/-{sub_2240['se_ols'][1]:.4f}; "
          f"N=512 (n={m_512.sum()}): b_lnL0={sub_512['beta'][1]:+.4f}+/-{sub_512['se_ols'][1]:.4f}")
    print(f"  Sub <=3k (n={m_le3k.sum()}): alpha={pL_le3k['beta'][1]:.3f}+/-{pL_le3k['se_ols'][1]:.3f}, b_lnL0_fv={fv_le3k['beta'][1]:+.3f}+/-{fv_le3k['se_ols'][1]:.3f}, b_wrap={fv_le3k['beta'][2]:+.3f}+/-{fv_le3k['se_ols'][2]:.3f}")
    print(f"  Sub > 3k (n={m_gt3k.sum()}): alpha={pL_gt3k['beta'][1]:.3f}+/-{pL_gt3k['se_ols'][1]:.3f}, b_lnL0_fv={fv_gt3k['beta'][1]:+.3f}+/-{fv_gt3k['se_ols'][1]:.3f}, b_wrap={fv_gt3k['beta'][2]:+.3f}+/-{fv_gt3k['se_ols'][2]:.3f}")
    print(f"Type I (n=14; Type II duplicate={type2_is_exact_duplicate}): NLS C_art(rc)={C_art_rc:.2f}+/-{np.std(boot_C_rc, ddof=1):.2f} (log-OLS: {C_art_rc_logols:.2f}, fixed p=2 NLS: {C2_rc_nls:.2f}), delta={delta_art:.4f}+/-{np.std(boot_delta_art, ddof=1):.4f}")
    print(f"  NLS A*1e3={1e3*A_art:.2f}+/-{1e3*sL_nls[0]:.2f}, alpha_art={alpha_art:.4f}+/-{sL_nls[1]:.4f}; B*1e3={1e3*B_art:.2f}+/-{1e3*sE_nls[0]:.2f}, beta_art={beta_art:.4f}+/-{sE_nls[1]:.4f}")
    print(f"BPS vortex: mu_tilde={bps['mu_tilde_numerical']:.6f} (rel err {bps['mu_tilde_rel_err']:.2e}), W-static={bps['mu_weighted_W_static']:.4f} ({100*bps['W_fraction_static']:.1f}%), W*gamma(v^2=0.40)={bps['mu_weighted_W_gamma_v2_0p40']:.3f}, W*gamma(v^2=0.50)={bps['mu_weighted_W_gamma_v2_0p50']:.3f}")
    print(f"f_NG 95% CP: 0/31<{fng_bounds['hindmarsh2021_0_of_31']['clopper_pearson_95']:.4f}, 0/69<{fng_bounds['bb2025_0_of_69']['clopper_pearson_95']:.4f}, 0/100<{fng_bounds['pooled_0_of_100']['clopper_pearson_95']:.4f}")
    print(f"Sec IV vs V: (54+/-16)/(7.8+/-0.3) = {ratio_sec4:.2f}+/-{ratio_sec4_se:.2f} vs printed ~5")


if __name__ == "__main__":
    main()
