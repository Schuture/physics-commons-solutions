#!/usr/bin/env python3
"""
Numerical fit suite for PC-011665:
Hadron-mass scheme dependence (p=std, E, D) in single-observable dijet thrust fits.

Runs:
  1. Test 1: 3-jet fixed-order NNLO benchmark (ALEPH 91.2 GeV, [0.10, 0.30], CFRMNO
     alpha_0(2 GeV), zeta(tau) vs zeta(0)=2) for comparison with 2501.18173 Table 7.
  2. Test 2: Primary single-observable dijet thrust fits ([(6 GeV)/Q, 0.15] and [0.05, 0.15])
     with SCET N3LL'+NNLO R-gap shape function, comparing p, E, D and testing floated
     shape-function width (Omega_2/Omega_1^2). Compares fitted Omega_1^E/Omega_1^p and
     Omega_1^D/Omega_1^p against MST (1209.3781) <g_E(r)>/<g_tau(r)> and Pythia8 soft/parton shifts.
     Includes one-at-a-time scale/profile variations common to all schemes on delta alpha_s = alpha_s^E - alpha_s^p.
  3. Test 3: Fit-window scan tau_max in {0.12, 0.15, 0.18, 0.22, 0.25, 0.30, 0.33}
     (candidates with Q >= 35 GeV, and separately ALEPH 91.2 GeV).
  4. Test 4: Breakdown of delta alpha_s by:
       (a) Perturbative order (N3LL'+NNLO vs NNLL'+NLO vs NLL'+LO vs FO NNLO)
       (b) Non-perturbative model (R-gap SF, MS-bar SF, 2-jet shift, FO+CFRMNO, with Gaussian SF in run_extra_checks.py)
       (c) Energy range (ALEPH 91.2, Z-pole all, [35,91.2], [130,207], [35,207], [14,207])
       (d) Migration method & covariance (bin-by-bin ratio, matrix-on-data w/ & w/o propagated
           cov, matrix-folded-into-theory, diagonal vs minimum-overlap systematic cov)
       (e) Pythia 8.319 MC systematics (ALEPH tune, DELPHI tune, Lund mod, VINCIA, limitTau0,
           visible-only/no-neutrinos, udsc-only/no-b, D-scheme 1 vs 5 decay repeats)
       (f) MC statistics convergence (50k, 100k, 200k, 500k at 91.2 GeV) & quadrature (n_quad=16,32,64)
  5. Test 5: Pure Pythia 8.319 self-closure test (fitting Pythia8 p, E, D pseudo-data directly).
  6. Test 6: Direct diagnostic of delta_tau_S(tau_p, Q) = <tau_S - tau_p>(tau_p, Q) scaling.
"""

import json
import math
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import time
import numpy as np
from scipy.optimize import least_squares

import thrust_theory as tt

DATA = Path(__file__).resolve().parent / "data"


# ---------------------------------------------------------------------------
# Helpers: bin-averaged theory with fast self-normalization
# ---------------------------------------------------------------------------
_NORM_CACHE = {}


def _norm_factor_scet(Q, as_mz, Omega1, ns_model, order, np_mode, prof_key, profile_params,
                      sigma_np, ope_profiles, omega2_scale, n_quad):
    key = (Q, as_mz, Omega1, ns_model, order, np_mode, prof_key,
           tuple(sorted((profile_params or {}).items())), sigma_np, ope_profiles,
           omega2_scale, n_quad)
    if key in _NORM_CACHE:
        return _NORM_CACHE[key]
    # Integrate over [0.002, 0.418] using clustered grid around peak
    edges = np.concatenate([
        np.linspace(0.002, 0.04, 16),
        np.linspace(0.04, 0.16, 17)[1:],
        np.linspace(0.16, 0.418, 17)[1:],
    ])
    mids = 0.5 * (edges[:-1] + edges[1:])
    wids = np.diff(edges)
    s = 0.0
    for t, w in zip(mids, wids):
        s += w * tt.eval_scet_thrust(
            float(t), Q, as_mz, Omega1, ns_model,
            order=order, np_mode=np_mode, profile_params=profile_params,
            sigma_np=sigma_np, n_quad=n_quad,
            ope_profiles=ope_profiles, omega2_scale=omega2_scale,
        )
    if s <= 0.1:
        s = 1.0
    _NORM_CACHE[key] = s
    return s


def eval_bin_scet(tau_lo, tau_hi, Q, as_mz, Omega1, ns_model, order=3,
                  np_mode="rgap_sf", profile_params=None, prof_key="def",
                  sigma_np=0.006, ope_profiles=True, omega2_scale=1.0,
                  self_norm=True, n_quad=32):
    # 2-pt Gauss-Legendre inside each bin (3-pt for wide bins > 0.03)
    nb = 3 if (tau_hi - tau_lo) > 0.03 else 2
    gx, gw = tt.legendre(nb)
    ts = 0.5 * (tau_hi - tau_lo) * gx + 0.5 * (tau_hi + tau_lo)
    val = 0.0
    for t, w in zip(ts, gw):
        val += 0.5 * w * tt.eval_scet_thrust(
            float(t), Q, as_mz, Omega1, ns_model,
            order=order, np_mode=np_mode, profile_params=profile_params,
            sigma_np=sigma_np, n_quad=n_quad, ope_profiles=ope_profiles,
            omega2_scale=omega2_scale,
        )
    if self_norm:
        nf = _norm_factor_scet(
            Q, as_mz, Omega1, ns_model, order, np_mode, prof_key, profile_params,
            sigma_np, ope_profiles, omega2_scale, n_quad,
        )
        return val / nf
    # FO sigma_NNLO / sigma_0 normalization
    a2 = tt.alpha_s_run(Q, as_mz, nloop=min(4, order + 1)) / (2.0 * tt.PI)
    fo_n = 1.0 + (tt.SIG1 * a2 if order >= 1 else 0.0) + (tt.SIG2 * a2**2 if order >= 2 else 0.0)
    return val / fo_n


def eval_bin_fo_shift(tau_lo, tau_hi, Q, as_mz, Omega1, ns_model, x_mu=0.5, order=3):
    gx, gw = tt.legendre(3)
    ts = 0.5 * (tau_hi - tau_lo) * gx + 0.5 * (tau_hi + tau_lo)
    val = 0.0
    d_sh = 2.0 * Omega1 / Q
    for t, w in zip(ts, gw):
        val += 0.5 * w * ns_model.fo_dsigma_dtau(
            float(t) - d_sh, Q, as_mz, x_mu=x_mu, order=order, norm_to_tot=True
        )
    return val


# ---------------------------------------------------------------------------
# Data assembly & migration application
# ---------------------------------------------------------------------------
def build_transition_matrix(T_counts: np.ndarray) -> np.ndarray:
    """P[i, j] = T[i, j] / sum_k T[i, k] = P(S in j | p in i)."""
    rs = T_counts.sum(axis=1, keepdims=True)
    P = np.zeros_like(T_counts, dtype=np.float64)
    good = (rs[:, 0] > 0)
    P[good] = T_counts[good] / rs[good]
    P[~good, np.arange(P.shape[0])[~good]] = 1.0
    return P


def build_inverse_matrix(T_counts: np.ndarray) -> np.ndarray:
    """Q[j, i] = T[i, j] / sum_k T[k, j] = P(p in i | S in j)."""
    cs = T_counts.sum(axis=0, keepdims=True)
    Q = np.zeros_like(T_counts.T, dtype=np.float64)
    good = (cs[0] > 0)
    Q[good] = (T_counts[:, good].T) / cs[0, good][:, None]
    Q[~good, np.arange(Q.shape[0])[~good]] = 1.0
    return Q


def make_exp_cov(bins, mode="diag"):
    n = len(bins)
    stat = np.array([b["stat"] for b in bins], dtype=np.float64)
    sys_e = np.array([b["sys"] for b in bins], dtype=np.float64)
    if mode == "min_overlap":
        # 2301.03607 Eq. (eq:MO): C_ij = stat_i^2 delta_ij + min(sys_i, sys_j)^2
        C = np.diag(stat**2) + np.minimum(sys_e[:, None], sys_e[None, :])**2
    else:
        C = np.diag(stat**2 + sys_e**2)
    return C


def lower_6Q(Q):
    """Exact 6 GeV / Q for a tabulated decimal energy in GeV."""
    return 6 / Fraction(str(Q))


def select_bin_mask(bins, tau_min, tau_max):
    """Keep positive-width bins with at least half their width in the window.

    Form exact rationals from the decimal edges (not their float bit patterns).
    In particular [0.14, 0.16] qualifies at a 0.15 upper cut if the lower cut
    is at or below 0.14. A window wholly inside a bin also needs half its width.
    The selected *whole* bins then enter all three fits.
    """
    left, right = Fraction(str(tau_min)), Fraction(str(tau_max))
    mask = np.zeros(len(bins), dtype=bool)
    for i, b in enumerate(bins):
        lo, hi = Fraction(str(b["tau_lo"])), Fraction(str(b["tau_hi"]))
        overlap = min(hi, right) - max(lo, left)
        mask[i] = hi > lo and 2 * overlap >= hi - lo
    return mask


def prepare_datasets(hd_list, mig_data, Q_lo=35.0, Q_hi=210.0, exps=None,
                     scheme="p", mig_method="ratio", cov_mode="diag",
                     tau_min_fn=None, tau_max=0.15, sys_override=None):
    """
    Returns list of dataset dicts ready for chi^2 evaluation:
      {key, exp, Q, bins, sel, y_obs, C_inv, fold_M}
    where:
      - mig_method == 'ratio': y_S = c_S * y_p (C scaled by c_S^2 diagonal / matrix)
      - mig_method == 'matrix_data_diag': y_S = (P^T @ (y_p * w)) / w, diagonal C scaled
      - mig_method == 'matrix_data_cov':  y_S = (P^T @ (y_p * w)) / w, full C_S = W^{-1} P^T W C_p W P W^{-1}
      - mig_method == 'matrix_theory':    y stays y_p with C_p; theory folded: th_p = (Q^T @ (th_S * w)) / w
    """
    ds_Q_map = mig_data["meta"]["dataset_Q_map"]
    out = []
    for d in hd_list:
        Q = d["Q"]
        if Q < Q_lo or Q > Q_hi:
            continue
        if exps is not None and d["exp"] not in exps:
            continue
        key = f"{d['exp']}_{d['Q']}"
        Qm = ds_Q_map[key]
        Qk = f"{Qm:.1f}"
        if sys_override and Qk in mig_data["systematics"][sys_override]:
            mblock = mig_data["systematics"][sys_override][Qk]["datasets"][key]
        else:
            mblock = mig_data["baseline"][Qk]["datasets"][key]

        bins = d["bins"]
        nb = len(bins)
        widths = np.array([b["tau_hi"] - b["tau_lo"] for b in bins], dtype=np.float64)
        y_p = np.array([b["val"] for b in bins], dtype=np.float64)
        # Keep separate sys only if dataset has it
        c_mode = cov_mode if d.get("has_separate_sys", False) else "diag"
        C_p = make_exp_cov(bins, mode=c_mode)

        t_min = tau_min_fn(Q) if tau_min_fn else lower_6Q(Q)
        mask = select_bin_mask(bins, t_min, tau_max)
        sel = np.where(mask)[0]
        if len(sel) == 0:
            continue

        if scheme == "p":
            y_obs = y_p[sel]
            C_sub = C_p[np.ix_(sel, sel)]
            fold_M = None
        else:
            Tk = "T_E" if scheme == "E" else "T_D"
            ck = "c_E" if scheme == "E" else "c_D"
            T_mat = np.array(mblock[Tk], dtype=np.float64)
            c_vec = np.array(mblock[ck], dtype=np.float64)
            P_mat = build_transition_matrix(T_mat)
            # Density transport operator M_d: n_j = sum_i n_i P_{ij} => y_j = (1/w_j) sum_i (y_i w_i) P_{ij}
            M_d = (widths[:, None] * P_mat) / widths[None, :]  # y_S = M_d^T @ y_p
            if mig_method == "ratio":
                y_all = y_p * c_vec
                C_all = (c_vec[:, None] * C_p) * c_vec[None, :]
                y_obs = y_all[sel]
                C_sub = C_all[np.ix_(sel, sel)]
                fold_M = None
            elif mig_method == "matrix_data_diag":
                y_all = M_d.T @ y_p
                C_full = M_d.T @ C_p @ M_d
                # Zero out off-diagonals
                C_diag = np.diag(np.diag(C_full))
                y_obs = y_all[sel]
                C_sub = C_diag[np.ix_(sel, sel)]
                fold_M = None
            elif mig_method == "matrix_data_cov":
                y_all = M_d.T @ y_p
                C_full = M_d.T @ C_p @ M_d
                # Regularize tiny nullspace if any (e.g. zero-count edge bins)
                y_obs = y_all[sel]
                C_sub = C_full[np.ix_(sel, sel)]
                C_sub = C_sub + 1e-12 * np.eye(len(sel)) * np.mean(np.diag(C_sub))
                fold_M = None
            elif mig_method == "matrix_theory":
                # Fold theory from S -> p: th_p = (1/w_i) sum_j (th_S_j w_j) Q_{ji}
                # P_{ij} maps p->S: n_S_j = sum_i n_p_i P_{ij}.
                # So Q_{ji} = P(p in i | S in j) maps S->p: th_p_i = sum_j th_S_j (w_j / w_i) Q_{ji}!
                Q_inv = build_inverse_matrix(T_mat)
                F_d = (widths[None, :] * Q_inv.T) / widths[:, None]  # th_p = F_d @ th_S
                y_obs = y_p[sel]
                C_sub = C_p[np.ix_(sel, sel)]
                fold_M = F_d[sel, :]  # shape (len(sel), nb)
            else:
                raise ValueError(f"Unknown mig_method={mig_method}")

        C_inv = np.linalg.inv(C_sub)
        out.append({
            "key": key,
            "exp": d["exp"],
            "Q": Q,
            "bins": bins,
            "sel": sel,
            "y_obs": y_obs,
            "C_inv": C_inv,
            "fold_M": fold_M,
        })
    return out


# ---------------------------------------------------------------------------
# Generic 2-parameter (or 3-parameter) chi^2 minimizer
# ---------------------------------------------------------------------------
def energy_grid(ds_list, interpolate=True):
    """Return the contributing energies and the SCET evaluation grid."""
    uniq_Qs = sorted({round(ds["Q"], 3) for ds in ds_list})
    if not interpolate or len(uniq_Qs) <= 7:
        return uniq_Qs, uniq_Qs
    q_lo_u, q_hi_u = uniq_Qs[0], uniq_Qs[-1]
    base_knots = [14.0, 22.0, 35.0, 48.0, 68.0, 91.2, 136.0, 207.0]
    knots = [q for q in base_knots if q_lo_u * 0.99 <= q <= q_hi_u * 1.01]
    if not knots or knots[0] > q_lo_u * 1.005:
        knots = [q_lo_u] + knots
    if knots[-1] < q_hi_u * 0.995:
        knots = knots + [q_hi_u]
    return uniq_Qs, sorted(set(knots))


def sample_info(ds_list):
    """Describe only the spectra actually entering the objective."""
    energies = sorted({ds["Q"] for ds in ds_list if len(ds["sel"])})
    return {
        "n_spectra": sum(1 for ds in ds_list if len(ds["sel"])),
        "n_Q": len(energies),
        "Q_range_GeV": [energies[0], energies[-1]],
        "n_pts": sum(len(ds["sel"]) for ds in ds_list),
    }


SCET_TGRID = (
    0.002, 0.006, 0.011, 0.018, 0.026, 0.036, 0.048, 0.062,
    0.078, 0.096, 0.116, 0.138, 0.164, 0.194, 0.226, 0.260,
    0.298, 0.338, 0.378, 0.418,
)
FO_NORM_TGRID = (
    0.015, 0.026, 0.039, 0.054, 0.070, 0.088, 0.108, 0.130,
    0.155, 0.184, 0.216, 0.250, 0.288, 0.328, 0.370, 0.415,
)


@lru_cache(maxsize=16384)
def scet_grid(tgrid, Q, as_mz, p2, ns_model, order, np_mode, profile_items,
              sig_np, n_quad, ope_profiles, om2_sc):
    """Reuse unchanged theory values across fits, with full-precision keys."""
    pp = dict(profile_items)
    return np.array([
        tt.eval_scet_thrust(t, Q, as_mz, p2, ns_model, order=order, np_mode=np_mode,
                            profile_params=pp, sigma_np=sig_np, n_quad=n_quad,
                            ope_profiles=ope_profiles, omega2_scale=om2_sc)
        for t in tgrid
    ])


def shifted_density(sp, tau, Q, coeffs):
    """Apply the empirical inverse-coordinate ansatz and its Jacobian."""
    c0, c1, c2, cL = coeffs
    dt = (c0 + c1 * tau + c2 / (Q * tau) + cL * math.log(Q / 91.2)) / Q
    deriv = (c1 - c2 / (Q * tau**2)) / Q
    return (1.0 - deriv) * sp(tau - dt)


def fit_datasets(ds_list, ns_model, model="scet", order=3, np_mode="rgap_sf",
                 profile_params=None, prof_key="def", ope_profiles=True,
                 self_norm=True, x_mu=0.5, zeta_mode="3j", n_quad=32,
                 float_sigma=False, float_omega2=False, init=None,
                 sigma_fixed=0.006, interpolate_Q=True, shift_coeffs=None):
    uniq_Qs, eval_Qs = energy_grid(ds_list, interpolate_Q and model == "scet")
    use_q_interp = (eval_Qs != uniq_Qs)
    use_self_norm = self_norm and (np_mode != "shift")
    tgrid = SCET_TGRID if use_self_norm else FO_NORM_TGRID
    profile_items = tuple(sorted((profile_params or {}).items()))
    if shift_coeffs is not None and (model != "scet" or any(d["fold_M"] is not None for d in ds_list)):
        raise ValueError("The shift diagnostic requires SCET without matrix folding.")
    chol_list = []
    for ds in ds_list:
        L = np.linalg.cholesky(ds["C_inv"])  # C_inv = L L^T
        chol_list.append(L.T)  # || L^T r ||^2 = r^T C_inv r

    n_pts = sum(len(ds["sel"]) for ds in ds_list)

    def residuals(params):
        as_mz = float(params[0])
        p2 = float(params[1])
        p3 = float(params[2]) if len(params) >= 3 else None
        sig_np = p3 if float_sigma else sigma_fixed
        om2_sc = p3 if float_omega2 else 1.0
        from scipy.interpolate import PchipInterpolator, CubicSpline
        q_mat = {}
        q_splines = {}
        if model == "scet":
            for Q_val in eval_Qs:
                ygrid = scet_grid(tgrid, Q_val, as_mz, p2, ns_model, order, np_mode,
                                  profile_items, sig_np, n_quad, ope_profiles, om2_sc)
                if use_self_norm:
                    sp_raw = PchipInterpolator(tgrid, ygrid, extrapolate=False)
                    nf = float(sp_raw.integrate(0.002, 0.418))
                    if nf <= 0.1 or not math.isfinite(nf):
                        nf = 1.0
                    yn = ygrid / nf
                else:
                    a2 = tt.alpha_s_run(Q_val, as_mz, nloop=min(4, order + 1)) / (2.0 * tt.PI)
                    fo_n = 1.0 + (tt.SIG1 * a2 if order >= 1 else 0.0) + (tt.SIG2 * a2**2 if order >= 2 else 0.0)
                    yn = ygrid / fo_n
                q_mat[Q_val] = yn
                if not use_q_interp:
                    q_splines[Q_val] = PchipInterpolator(tgrid, yn, extrapolate=False)

            if use_q_interp:
                log_q_knots = np.log(np.array(eval_Qs, dtype=np.float64))
                Y_knots = np.vstack([q_mat[q] for q in eval_Qs])  # shape (nK, nT)
                sp_logQ = CubicSpline(log_q_knots, Y_knots, axis=0, extrapolate=True)
                for Q_val in uniq_Qs:
                    yn = sp_logQ(math.log(Q_val))
                    q_splines[Q_val] = PchipInterpolator(tgrid, yn, extrapolate=False)

        def _get_q_spline(Q_val):
            return q_splines[round(Q_val, 3)]

        gx4, gw4 = tt.legendre(4)
        res_all = []
        for ds, Lt in zip(ds_list, chol_list):
            Q = ds["Q"]
            bins = ds["bins"]
            sel = ds["sel"]
            fm = ds["fold_M"]
            sp = _get_q_spline(Q) if model == "scet" else None
            if fm is None:
                th = np.empty(len(sel), dtype=np.float64)
                for ii, idx in enumerate(sel):
                    b = bins[idx]
                    if model == "scet":
                        lo = max(0.002, b["tau_lo"])
                        hi = min(0.418, b["tau_hi"])
                        if hi <= lo:
                            th[ii] = 0.0
                        else:
                            ts = 0.5 * (hi - lo) * gx4 + 0.5 * (hi + lo)
                            density = sp(ts) if shift_coeffs is None else shifted_density(sp, ts, Q, shift_coeffs)
                            th[ii] = 0.5 * float(np.sum(gw4 * density))
                    elif model == "fo_shift":
                        th[ii] = eval_bin_fo_shift(b["tau_lo"], b["tau_hi"], Q, as_mz, p2, ns_model, x_mu=x_mu, order=order)
                    elif model == "cfrmno_fo":
                        th[ii] = tt.eval_cfrmno_fo_bin(b["tau_lo"], b["tau_hi"], Q, as_mz, p2, ns_model, x_mu=x_mu, zeta_mode=zeta_mode, order=order)
            else:
                th_all = np.zeros(len(bins), dtype=np.float64)
                for idx, b in enumerate(bins):
                    if b["tau_hi"] > 0.01 and b["tau_lo"] < 0.40:
                        if model == "scet":
                            lo = max(0.002, b["tau_lo"])
                            hi = min(0.418, b["tau_hi"])
                            if hi > lo:
                                ts = 0.5 * (hi - lo) * gx4 + 0.5 * (hi + lo)
                                th_all[idx] = 0.5 * float(np.sum(gw4 * sp(ts)))
                        elif model == "fo_shift":
                            th_all[idx] = eval_bin_fo_shift(b["tau_lo"], b["tau_hi"], Q, as_mz, p2, ns_model, x_mu=x_mu, order=order)
                        elif model == "cfrmno_fo":
                            th_all[idx] = tt.eval_cfrmno_fo_bin(b["tau_lo"], b["tau_hi"], Q, as_mz, p2, ns_model, x_mu=x_mu, zeta_mode=zeta_mode, order=order)
                th = fm @ th_all
            r = th - ds["y_obs"]
            res_all.append(Lt @ r)
        return np.concatenate(res_all)

    if init is None:
        if model == "cfrmno_fo":
            x0 = np.array([0.116, 0.55])
            lb = np.array([0.095, 0.20])
            ub = np.array([0.140, 1.20])
        elif float_sigma:
            x0 = np.array([0.114, 0.30, 0.006])
            lb = np.array([0.095, 0.05, 0.001])
            ub = np.array([0.140, 1.00, 0.025])
        elif float_omega2:
            x0 = np.array([0.114, 0.31, 1.00])
            lb = np.array([0.095, 0.08, 0.86])
            ub = np.array([0.140, 1.00, 1.40])
        else:
            x0 = np.array([0.114, 0.31])
            lb = np.array([0.095, 0.08])
            ub = np.array([0.140, 1.00])
    else:
        x0 = np.array(init, dtype=np.float64)
        lb = np.array([0.090, 0.05] + ([0.001] if float_sigma else ([0.86] if float_omega2 else [])))
        ub = np.array([0.145, 1.20] + ([0.030] if float_sigma else ([1.40] if float_omega2 else [])))

    x0 = np.clip(x0, lb + 1e-4, ub - 1e-4)
    # Rescale step sizes (alpha_s ~ 0.01, Omega1 ~ 0.1) via x_scale='jac'
    sol = least_squares(residuals, x0, bounds=(lb, ub), x_scale="jac", ftol=1e-5, xtol=1e-5, max_nfev=80)
    chi2 = float(np.sum(sol.fun**2))
    dof = n_pts - len(x0)
    # Parameter covariance from Jacobian (J^T J)^{-1}
    J = sol.jac
    try:
        cov = np.linalg.inv(J.T @ J)
        errs = np.sqrt(np.maximum(0.0, np.diag(cov)))
        corr01 = float(cov[0, 1] / (errs[0] * errs[1])) if errs[0] > 0 and errs[1] > 0 else 0.0
    except np.linalg.LinAlgError:
        errs = np.zeros(len(x0))
        corr01 = 0.0
    out = {
        "as_mz": float(sol.x[0]),
        "as_err": float(errs[0]),
        "p2": float(sol.x[1]),
        "p2_err": float(errs[1]),
        "corr_01": corr01,
        "chi2": chi2,
        **sample_info(ds_list),
        "Q_eval_GeV": eval_Qs,
        "dof": dof,
        "chi2_dof": chi2 / dof if dof > 0 else 0.0,
        "nfev": sol.nfev,
        "success": bool(sol.success),
    }
    if len(sol.x) >= 3:
        out["p3"] = float(sol.x[2])
        out["p3_err"] = float(errs[2])
    return out


def run_ped_triplet(hd_list, mig_data, ns_model, label="", **kw):
    ds_kw = {k: kw.pop(k) for k in ["Q_lo", "Q_hi", "exps", "mig_method", "cov_mode", "tau_min_fn", "tau_max", "sys_override"] if k in kw}
    res = {}
    prev_init = kw.pop("init", None)
    for sch in ("p", "E", "D"):
        ds = prepare_datasets(hd_list, mig_data, scheme=sch, **ds_kw)
        r = fit_datasets(ds, ns_model, init=prev_init, **kw)
        res[sch] = r
        # Start E and D at the fitted p parameters.
        if sch == "p" and r["success"]:
            prev_init = [r["as_mz"], r["p2"]] + ([r["p3"]] if "p3" in r else [])
    res["d_as_E"] = res["E"]["as_mz"] - res["p"]["as_mz"]
    res["d_as_D"] = res["D"]["as_mz"] - res["p"]["as_mz"]
    res["ratio_p2_E"] = res["E"]["p2"] / res["p"]["p2"] if res["p"]["p2"] > 0 else 0.0
    res["ratio_p2_D"] = res["D"]["p2"] / res["p"]["p2"] if res["p"]["p2"] > 0 else 0.0
    if label:
        print(f"  {label:38s} | n={res['p']['n_pts']} | p={res['p']['as_mz']:.5f}({res['p']['p2']:.3f},c={res['p']['chi2_dof']:.2f}) "
              f"| E={res['E']['as_mz']:.5f}({res['E']['p2']:.3f},c={res['E']['chi2_dof']:.2f}) "
              f"| D={res['D']['as_mz']:.5f}({res['D']['p2']:.3f},c={res['D']['chi2_dof']:.2f}) "
              f"| dE={res['d_as_E']:+.5f} dD={res['d_as_D']:+.5f} rO1E={res['ratio_p2_E']:.3f}", flush=True)
    return res


def main():
    t0 = time.time()
    with open(DATA / "thrust_hepdata.json") as f:
        hd_list = json.load(f)["datasets"]
    with open(DATA / "pythia_migrations.json") as f:
        mig_data = json.load(f)
    ns = tt.NonSingularModel(DATA / "weinzierl_thrust.json")
    print(f"Loaded {len(hd_list)} datasets, Weinzierl f1_diff_max={ns.f1_diff_max:.3e}, f3_chi2={ns.f3_chi2_dof:.3f}", flush=True)

    all_res = {
        "weinzierl_checks": {"f1_diff_max": ns.f1_diff_max, "f3_chi2_dof": ns.f3_chi2_dof},
        "mst_pythia_summary": {},
        "test1_3jet_fo_benchmark": {},
        "test2_primary_dijet": {},
        "test2_profile_scan": {},
        "test2_omega2_float": {},
        "test3_window_scan": {},
        "test4_orders": {},
        "test4_np_models": {},
        "test4_energies": {},
        "test4_migration_methods": {},
        "test4_pythia_systematics": {},
        "test4_mc_convergence": {},
        "test4_quad_convergence": {},
        "test5_pythia_self_closure": {},
        "test6_delta_tau_diag": {},
    }

    # Record MST & parton-level comparisons from Pythia8
    for Qk in ("35.0", "44.0", "91.2", "133.0", "189.0", "206.0"):
        b = mig_data["baseline"][Qk]
        p = mig_data["parton_level"].get(Qk, {})
        Q = float(Qk)
        entry = {
            "mean_tau_p": b["mean_tau_p"],
            "mean_tau_E": b["mean_tau_E"],
            "mean_tau_D": b["mean_tau_D"],
            "mean_dE_win": b["mean_dE_win"],
            "mean_dD_win": b["mean_dD_win"],
            "mst_elliptic": {k: v for k, v in b["soft_mst"]["r_elliptic_pT1.5_y1.0"].items() if isinstance(v, float)},
            "mst_direct_pT1.5_y1.0": b["soft_mst"]["direct_cuts"]["pT<1.5_y<1.0"],
            "mst_direct_pT1.5_y1.5": b["soft_mst"]["direct_cuts"]["pT<1.5_y<1.5"],
        }
        if p:
            tp = p["mean_tau_parton"]
            entry["mean_tau_parton"] = tp
            entry["O1_eff_p_GeV"] = 0.5 * Q * (b["mean_tau_p"] - tp)
            entry["O1_eff_E_GeV"] = 0.5 * Q * (b["mean_tau_E"] - tp)
            entry["O1_eff_D_GeV"] = 0.5 * Q * (b["mean_tau_D"] - tp)
            entry["O1_ratio_E_p"] = entry["O1_eff_E_GeV"] / entry["O1_eff_p_GeV"]
            entry["O1_ratio_D_p"] = entry["O1_eff_D_GeV"] / entry["O1_eff_p_GeV"]
        all_res["mst_pythia_summary"][Qk] = entry

    # ------------------------------------------------------------------
    # TEST 1: 3-jet FO NNLO benchmark (2501.18173 Table 7)
    # ------------------------------------------------------------------
    print("\n=== TEST 1: 3-jet FO NNLO benchmark (ALEPH 91.2, 2501.18173 Table 7) ===", flush=True)
    for zm in ("3j", "2j"):
        for lbl, tmin, tmax in [("AL91_[0.10,0.30]", 0.10, 0.30), ("AL91_[0.067,0.30]", 0.067, 0.30), ("AL91_[0.15,0.30]", 0.15, 0.30)]:
            r = run_ped_triplet(
                hd_list, mig_data, ns, label=f"FO_CFRMNO({zm}) {lbl}",
                Q_lo=90.5, Q_hi=92.0, exps={"ALEPH"},
                mig_method="matrix_data_cov", cov_mode="min_overlap",
                tau_min_fn=lambda q, tm=tmin: tm, tau_max=tmax,
                model="cfrmno_fo", x_mu=0.5, zeta_mode=zm, order=3,
            )
            all_res["test1_3jet_fo_benchmark"][f"{zm}_{lbl}"] = r
    # Also diagonal cov check for [0.10, 0.30]
    for zm in ("3j", "2j"):
        r = run_ped_triplet(
            hd_list, mig_data, ns, label=f"FO_CFRMNO({zm},diag) AL91_[0.10,0.30]",
            Q_lo=90.5, Q_hi=92.0, exps={"ALEPH"},
            mig_method="ratio", cov_mode="diag",
            tau_min_fn=lambda q: 0.10, tau_max=0.30,
            model="cfrmno_fo", x_mu=0.5, zeta_mode=zm, order=3,
        )
        all_res["test1_3jet_fo_benchmark"][f"{zm}_diag_010_030"] = r

    # ------------------------------------------------------------------
    # TEST 2: Primary single-observable dijet thrust fits (SCET N3LL'+NNLO R-gap)
    # ------------------------------------------------------------------
    print("\n=== TEST 2: Primary dijet thrust fits (SCET N3LL'+NNLO R-gap) ===", flush=True)
    for lbl, tfn, tmax, qlo in [
        ("ME35_[(6/Q),0.15]", lower_6Q, 0.15, 35.0),
        ("ME35_[0.05,0.15]", lambda q: 0.05, 0.15, 35.0),
        ("ME35_[(6/Q),0.33]", lower_6Q, 0.33, 35.0),
        ("ME14_[(6/Q),0.15]", lower_6Q, 0.15, 14.0),
    ]:
        r = run_ped_triplet(
            hd_list, mig_data, ns, label=lbl,
            Q_lo=qlo, Q_hi=210.0, mig_method="ratio", cov_mode="diag",
            tau_min_fn=tfn, tau_max=tmax,
            model="scet", order=3, np_mode="rgap_sf",
        )
        all_res["test2_primary_dijet"][lbl] = r

    # Floated shape-function width Omega_2 / Omega_1^2 on ME35 [(6/Q), 0.15] & ALEPH 91.2
    print("\n  -- Floated Omega_2/Omega_1^2 check --", flush=True)
    for lbl, qlo, qhi, exps in [
        ("ME35_[(6/Q),0.15]_om2", 35.0, 210.0, None),
        ("AL91_[6/Q,0.15]_om2", 90.5, 92.0, {"ALEPH"}),
    ]:
        r = run_ped_triplet(
            hd_list, mig_data, ns, label=lbl,
            Q_lo=qlo, Q_hi=qhi, exps=exps, mig_method="ratio", cov_mode="diag",
            tau_min_fn=lower_6Q, tau_max=0.15,
            model="scet", order=3, np_mode="rgap_sf", float_omega2=True,
        )
        all_res["test2_omega2_float"][lbl] = r

    # Correlated perturbative profile-parameter variations on ME35 [(6/Q), 0.15]
    print("\n  -- Correlated profile variations (ME35 [(6/Q), 0.15]) --", flush=True)
    prof_vars = {
        "default": {},
        "eH_0.5": {"eH": 0.5},
        "eH_2.0": {"eH": 2.0},
        "rs_1.5": {"rs": 1.5},
        "rs_2.5": {"rs": 2.5},
        "eJ_-1.5": {"eJ": -1.5},
        "eJ_+1.5": {"eJ": +1.5},
        "ns_-1": {"ns": -1.0},
        "ns_+1": {"ns": +1.0},
    }
    for pk, pp in prof_vars.items():
        r = run_ped_triplet(
            hd_list, mig_data, ns, label=f"prof_{pk}",
            Q_lo=35.0, Q_hi=210.0, mig_method="ratio", cov_mode="diag",
            tau_min_fn=lower_6Q, tau_max=0.15,
            model="scet", order=3, np_mode="rgap_sf",
            profile_params=pp, prof_key=pk,
        )
        all_res["test2_profile_scan"][pk] = r

    # ------------------------------------------------------------------
    # TEST 3: Window scan tau_max in {0.12, 0.15, 0.18, 0.22, 0.25, 0.30, 0.33}
    # ------------------------------------------------------------------
    print("\n=== TEST 3: Window scan tau_max (ME35 [(6/Q), tau_max] & AL91 [0.06, tau_max]) ===", flush=True)
    for tmax in (0.12, 0.15, 0.18, 0.22, 0.25, 0.30, 0.33):
        r = run_ped_triplet(
            hd_list, mig_data, ns, label=f"ME35_6Q_{tmax:.2f}",
            Q_lo=35.0, Q_hi=210.0, mig_method="ratio", cov_mode="diag",
            tau_min_fn=lower_6Q, tau_max=tmax,
            model="scet", order=3, np_mode="rgap_sf",
        )
        all_res["test3_window_scan"][f"ME35_6Q_{tmax:.2f}"] = r
    for tmax in (0.12, 0.15, 0.18, 0.22, 0.25, 0.30, 0.33):
        r = run_ped_triplet(
            hd_list, mig_data, ns, label=f"AL91_06_{tmax:.2f}",
            Q_lo=90.5, Q_hi=92.0, exps={"ALEPH"}, mig_method="ratio", cov_mode="diag",
            tau_min_fn=lambda q: 0.06, tau_max=tmax,
            model="scet", order=3, np_mode="rgap_sf",
        )
        all_res["test3_window_scan"][f"AL91_06_{tmax:.2f}"] = r

    # ------------------------------------------------------------------
    # TEST 4a: Order comparison (N3LL'+NNLO vs NNLL'+NLO vs NLL'+LO vs FO NNLO)
    # ------------------------------------------------------------------
    print("\n=== TEST 4a: Order / Resummation vs FO breakdown (ME35 [(6/Q), 0.15] & [(6/Q), 0.30]) ===", flush=True)
    for tmax in (0.15, 0.30):
        for ord_n, onm in [(3, "N3LL'+NNLO"), (2, "NNLL'+NLO"), (1, "NLL'+LO")]:
            r = run_ped_triplet(
                hd_list, mig_data, ns, label=f"{onm} [6/Q,{tmax:.2f}]",
                Q_lo=35.0, Q_hi=210.0, mig_method="ratio", cov_mode="diag",
                tau_min_fn=lower_6Q, tau_max=tmax,
                model="scet", order=ord_n, np_mode="rgap_sf",
            )
            all_res["test4_orders"][f"{onm}_{tmax:.2f}"] = r
        for xm in (0.5, 1.0):
            r = run_ped_triplet(
                hd_list, mig_data, ns, label=f"FO_NNLO(xR={xm}) [6/Q,{tmax:.2f}]",
                Q_lo=35.0, Q_hi=210.0, mig_method="ratio", cov_mode="diag",
                tau_min_fn=lower_6Q, tau_max=tmax,
                model="fo_shift", order=3, x_mu=xm,
            )
            all_res["test4_orders"][f"FO_NNLO_x{xm}_{tmax:.2f}"] = r

    # ------------------------------------------------------------------
    # TEST 4b: Non-perturbative model breakdown (ME35 [(6/Q), 0.15])
    # ------------------------------------------------------------------
    print("\n=== TEST 4b: NP model breakdown (ME35 [(6/Q), 0.15]) ===", flush=True)
    for nm, kw_m in [
        ("rgap_sf", {"model": "scet", "order": 3, "np_mode": "rgap_sf"}),
        ("rgap_sf_noOPE", {"model": "scet", "order": 3, "np_mode": "rgap_sf", "ope_profiles": False}),
        ("rgap_sf_FOnorm", {"model": "scet", "order": 3, "np_mode": "rgap_sf", "self_norm": False}),
        ("msbar_sf", {"model": "scet", "order": 3, "np_mode": "msbar_sf"}),
        ("shift_2j", {"model": "scet", "order": 3, "np_mode": "shift"}),
        # A normalized two-sided Gaussian is fitted in run_extra_checks.py.
        ("cfrmno_fo_3j", {"model": "cfrmno_fo", "order": 3, "x_mu": 0.5, "zeta_mode": "3j"}),
        ("cfrmno_fo_2j", {"model": "cfrmno_fo", "order": 3, "x_mu": 0.5, "zeta_mode": "2j"}),
    ]:
        r = run_ped_triplet(
            hd_list, mig_data, ns, label=nm,
            Q_lo=35.0, Q_hi=210.0, mig_method="ratio", cov_mode="diag",
            tau_min_fn=lower_6Q, tau_max=0.15, **kw_m,
        )
        all_res["test4_np_models"][nm] = r

    # ------------------------------------------------------------------
    # TEST 4c: Energy-range lever-arm breakdown
    # ------------------------------------------------------------------
    print("\n=== TEST 4c: Energy range breakdown ([(6/Q), 0.15], N3LL'+NNLO R-gap) ===", flush=True)
    for lbl, qlo, qhi, exps in [
        ("ALEPH_91.2", 90.5, 92.0, {"ALEPH"}),
        ("Zpole_all", 90.5, 92.0, None),
        ("LowQ_35_91.2", 35.0, 92.0, None),
        ("HighQ_130_207", 129.0, 210.0, None),
        ("ME35_207", 35.0, 210.0, None),
        ("ME14_207", 14.0, 210.0, None),
    ]:
        r = run_ped_triplet(
            hd_list, mig_data, ns, label=lbl,
            Q_lo=qlo, Q_hi=qhi, exps=exps, mig_method="ratio", cov_mode="diag",
            tau_min_fn=lower_6Q, tau_max=0.15,
            model="scet", order=3, np_mode="rgap_sf",
        )
        all_res["test4_energies"][lbl] = r

    # ------------------------------------------------------------------
    # TEST 4d: Migration method & covariance breakdown
    # ------------------------------------------------------------------
    print("\n=== TEST 4d: Migration method & covariance breakdown ===", flush=True)
    for lbl, qlo, qhi, exps, tmax in [
        ("ME35_[6/Q,0.15]", 35.0, 210.0, None, 0.15),
        ("AL91_[6/Q,0.15]", 90.5, 92.0, {"ALEPH"}, 0.15),
    ]:
        for mm, cm in [
            ("ratio", "diag"),
            ("ratio", "min_overlap"),
            ("matrix_data_diag", "diag"),
            ("matrix_data_cov", "diag"),
            ("matrix_data_cov", "min_overlap"),
            ("matrix_theory", "diag"),
            ("matrix_theory", "min_overlap"),
        ]:
            r = run_ped_triplet(
                hd_list, mig_data, ns, label=f"{lbl} {mm}/{cm[:4]}",
                Q_lo=qlo, Q_hi=qhi, exps=exps, mig_method=mm, cov_mode=cm,
                tau_min_fn=lower_6Q, tau_max=tmax,
                model="scet", order=3, np_mode="rgap_sf",
            )
            all_res["test4_migration_methods"][f"{lbl}_{mm}_{cm}"] = r

    # ------------------------------------------------------------------
    # TEST 4e: Pythia 8.319 MC systematics (on ALEPH 91.2 + JADE 44 + ALEPH 189)
    # ------------------------------------------------------------------
    print("\n=== TEST 4e: Pythia8 MC systematics (Q = 44, 91.2, 189 GeV, [(6/Q), 0.15]) ===", flush=True)
    sys_sub_exps = [d for d in hd_list if (d["exp"] == "ALEPH" and abs(d["Q"] - 91.2) < 0.2)
                    or (d["exp"] == "ALEPH" and abs(d["Q"] - 189.0) < 0.5)
                    or (d["exp"] == "JADE" and abs(d["Q"] - 44.0) < 0.5)]
    for sname in [None, "tune_aleph", "tune_delphi", "lund_mod", "vincia", "limitTau0_10mm"]:
        r = run_ped_triplet(
            sys_sub_exps, mig_data, ns, label=f"sys_{sname or 'monash_def'}",
            Q_lo=40.0, Q_hi=195.0, mig_method="ratio", cov_mode="diag",
            tau_min_fn=lower_6Q, tau_max=0.15,
            model="scet", order=3, np_mode="rgap_sf", sys_override=sname,
        )
        all_res["test4_pythia_systematics"][sname or "monash_def"] = r

    # udsc-only & visible-only (no neutrinos) on ALEPH 91.2 GeV
    al91_only = [d for d in hd_list if d["exp"] == "ALEPH" and abs(d["Q"] - 91.2) < 0.2]
    r_udsc = run_ped_triplet(
        al91_only, mig_data, ns, label="AL91_sys_udsc_only",
        Q_lo=90.0, Q_hi=92.0, mig_method="ratio", cov_mode="diag",
        tau_min_fn=lower_6Q, tau_max=0.15,
        model="scet", order=3, np_mode="rgap_sf", sys_override="udsc_only",
    )
    all_res["test4_pythia_systematics"]["AL91_udsc_only"] = r_udsc

    # Visible-only check using baseline['91.2']['visible_only_check'] ratios on ALEPH 91.2
    voc = mig_data["baseline"]["91.2"]["visible_only_check"]
    r_vis = {}
    for sch in ("p", "E", "D"):
        bins = al91_only[0]["bins"]
        sel = np.where(select_bin_mask(bins, lower_6Q(91.2), 0.15))[0]
        c_vec = np.ones(len(bins)) if sch == "p" else np.array(voc["c_E" if sch == "E" else "c_D"][:len(bins)])
        y_obs = np.array([bins[i]["val"] * c_vec[i] for i in sel])
        C_sub = np.diag([(bins[i]["stat"]**2 + bins[i]["sys"]**2) * c_vec[i]**2 for i in sel])
        ds_v = [{"key": "AL91_vis", "exp": "ALEPH", "Q": 91.2, "bins": bins, "sel": sel,
                 "y_obs": y_obs, "C_inv": np.linalg.inv(C_sub), "fold_M": None}]
        r_vis[sch] = fit_datasets(ds_v, ns, model="scet", order=3, np_mode="rgap_sf")
    r_vis["d_as_E"] = r_vis["E"]["as_mz"] - r_vis["p"]["as_mz"]
    r_vis["d_as_D"] = r_vis["D"]["as_mz"] - r_vis["p"]["as_mz"]
    all_res["test4_pythia_systematics"]["AL91_visible_only"] = r_vis
    print(f"  {'AL91_visible_only (no nu)':38s} | dE={r_vis['d_as_E']:+.5f} dD={r_vis['d_as_D']:+.5f}", flush=True)

    # ------------------------------------------------------------------
    # TEST 4f: MC statistics convergence (50k, 100k, 200k, 500k at 91.2 GeV) & n_quad
    # ------------------------------------------------------------------
    print("\n=== TEST 4f: MC statistics & quadrature convergence ===", flush=True)
    chks = mig_data["baseline"]["91.2"]["checkpoints"]
    for nk in ("50000", "100000", "200000", "500000"):
        ck = chks[nk]
        # Build pseudo dataset on ALEPH 91.2 (selected bins have Δτ=0.01)
        bins = al91_only[0]["bins"]
        sel = np.where(select_bin_mask(bins, lower_6Q(91.2), 0.15))[0]
        rs_n = {}
        for sch in ("p", "E", "D"):
            cv = np.ones(len(bins)) if sch == "p" else np.array(ck["c_E_u_all" if sch == "E" else "c_D_u_all"])
            y_obs = np.array([bins[i]["val"] * cv[i] for i in sel])
            C_sub = np.diag([(bins[i]["stat"]**2 + bins[i]["sys"]**2) * cv[i]**2 for i in sel])
            ds_n = [{"key": f"AL91_{nk}", "exp": "ALEPH", "Q": 91.2, "bins": bins, "sel": sel,
                     "y_obs": y_obs, "C_inv": np.linalg.inv(C_sub), "fold_M": None}]
            rs_n[sch] = fit_datasets(ds_n, ns, model="scet", order=3, np_mode="rgap_sf")
        rs_n["d_as_E"] = rs_n["E"]["as_mz"] - rs_n["p"]["as_mz"]
        rs_n["d_as_D"] = rs_n["D"]["as_mz"] - rs_n["p"]["as_mz"]
        rs_n["mean_dE_win"] = ck["mean_dE_win"]
        rs_n["mean_dD_win"] = ck["mean_dD_win"]
        all_res["test4_mc_convergence"][nk] = rs_n
        print(f"  MC N={int(nk):6d}: dE={rs_n['d_as_E']:+.5f}, dD={rs_n['d_as_D']:+.5f}, <dE_win>={ck['mean_dE_win']:.6f}, <dD_win>={ck['mean_dD_win']:.6f}", flush=True)

    # D-scheme 5-repeat check
    d5 = mig_data["d_repeat_check"]
    bins = al91_only[0]["bins"]
    sel = np.where(select_bin_mask(bins, lower_6Q(91.2), 0.15))[0]
    cv5 = np.array(d5["c_D_u_05_15"])
    y5 = np.array([bins[i]["val"] * cv5[i - 5] for i in sel])
    C5 = np.diag([(bins[i]["stat"]**2 + bins[i]["sys"]**2) * cv5[i - 5]**2 for i in sel])
    r_d5 = fit_datasets([{"key": "AL91_D5", "exp": "ALEPH", "Q": 91.2, "bins": bins, "sel": sel,
                          "y_obs": y5, "C_inv": np.linalg.inv(C5), "fold_M": None}],
                        ns, model="scet", order=3, np_mode="rgap_sf")
    all_res["test4_mc_convergence"]["D_5repeat"] = {
        "as_mz": r_d5["as_mz"], "p2": r_d5["p2"],
        "d_as_D_vs_p_500k": r_d5["as_mz"] - all_res["test4_mc_convergence"]["500000"]["p"]["as_mz"],
        "mean_dD_win_5rep": d5["mean_dD_win"],
    }

    # Quadrature convergence (n_quad = 16, 32, 64) on ME35 [(6/Q), 0.15]
    for nq in (16, 32, 64):
        r = run_ped_triplet(
            hd_list, mig_data, ns, label=f"n_quad={nq}",
            Q_lo=35.0, Q_hi=210.0, mig_method="ratio", cov_mode="diag",
            tau_min_fn=lower_6Q, tau_max=0.15,
            model="scet", order=3, np_mode="rgap_sf", n_quad=nq,
        )
        all_res["test4_quad_convergence"][str(nq)] = r

    # ------------------------------------------------------------------
    # TEST 5: Pure Pythia 8.319 self-closure test (multi-energy pseudo-data)
    # ------------------------------------------------------------------
    print("\n=== TEST 5: Pure Pythia 8.319 self-closure (Q=35,44,66,91.2,133,161,172,189,200,206) ===", flush=True)
    py_Qs = ["35.0", "44.0", "66.0", "91.2", "133.0", "161.0", "172.0", "189.0", "200.0", "206.0"]
    for tmax in (0.12, 0.15, 0.22, 0.30, 0.33):
        rp = {}
        for sch in ("p", "E", "D"):
            ds_py = []
            for Qk in py_Qs:
                Q = float(Qk)
                b = mig_data["baseline"][Qk]["univ_50"]
                nev = mig_data["baseline"][Qk]["n_events"]
                ed = b["edges"]
                cnts = np.array(b[f"counts_{sch}"], dtype=np.float64)
                dens = np.array(b[f"dens_{sch}"], dtype=np.float64)
                bins_p = [{"tau_lo": ed[i], "tau_hi": ed[i + 1], "val": dens[i],
                           "stat": max(math.sqrt(max(cnts[i], 1.0)) / (nev * 0.01), 1e-4)}
                          for i in range(40)]
                sel = np.where(select_bin_mask(bins_p, lower_6Q(Q), tmax))[0]
                if len(sel) == 0: continue
                y_obs = np.array([bins_p[i]["val"] for i in sel])
                # Include 1% relative floor error so multi-energy pseudo-data isn't dominated solely by 500k 91.2 stats (matching real exp balance)
                errs2 = np.array([bins_p[i]["stat"]**2 + (0.01 * bins_p[i]["val"])**2 for i in sel])
                ds_py.append({"key": f"PY_{Qk}", "exp": "PY8", "Q": Q, "bins": bins_p, "sel": sel,
                              "y_obs": y_obs, "C_inv": np.diag(1.0 / errs2), "fold_M": None})
            rp[sch] = fit_datasets(ds_py, ns, model="scet", order=3, np_mode="rgap_sf")
        rp["d_as_E"] = rp["E"]["as_mz"] - rp["p"]["as_mz"]
        rp["d_as_D"] = rp["D"]["as_mz"] - rp["p"]["as_mz"]
        rp["ratio_p2_E"] = rp["E"]["p2"] / rp["p"]["p2"]
        rp["ratio_p2_D"] = rp["D"]["p2"] / rp["p"]["p2"]
        all_res["test5_pythia_self_closure"][f"PY_ME_{tmax:.2f}"] = rp
        print(f"  PY_ME_[6/Q,{tmax:.2f}] | p={rp['p']['as_mz']:.5f}({rp['p']['p2']:.3f}) "
              f"| E={rp['E']['as_mz']:.5f}({rp['E']['p2']:.3f}) "
              f"| D={rp['D']['as_mz']:.5f}({rp['D']['p2']:.3f}) "
              f"| dE={rp['d_as_E']:+.5f} dD={rp['d_as_D']:+.5f} rO1E={rp['ratio_p2_E']:.3f}", flush=True)

    # Also Pythia self-closure at single energy Q=91.2 & with pure 2-jet shift
    for nm, kw_m in [("rgap_sf", {"np_mode": "rgap_sf"}), ("shift_2j", {"np_mode": "shift"})]:
        rp = {}
        b = mig_data["baseline"]["91.2"]["univ_50"]
        nev = mig_data["baseline"]["91.2"]["n_events"]
        ed = b["edges"]
        for sch in ("p", "E", "D"):
            cnts = np.array(b[f"counts_{sch}"], dtype=np.float64)
            dens = np.array(b[f"dens_{sch}"], dtype=np.float64)
            bins_p = [{"tau_lo": ed[i], "tau_hi": ed[i + 1], "val": dens[i],
                       "stat": max(math.sqrt(max(cnts[i], 1.0)) / (nev * 0.01), 1e-4)} for i in range(40)]
            sel = np.where(select_bin_mask(bins_p, lower_6Q(91.2), 0.15))[0]
            y_obs = np.array([bins_p[i]["val"] for i in sel])
            errs2 = np.array([bins_p[i]["stat"]**2 + (0.01 * bins_p[i]["val"])**2 for i in sel])
            rp[sch] = fit_datasets([{"key": "PY_91.2", "exp": "PY8", "Q": 91.2, "bins": bins_p, "sel": sel,
                                     "y_obs": y_obs, "C_inv": np.diag(1.0 / errs2), "fold_M": None}],
                                   ns, model="scet", order=3, **kw_m)
        rp["d_as_E"] = rp["E"]["as_mz"] - rp["p"]["as_mz"]
        rp["d_as_D"] = rp["D"]["as_mz"] - rp["p"]["as_mz"]
        all_res["test5_pythia_self_closure"][f"PY_91.2_{nm}_0.15"] = rp

    # ------------------------------------------------------------------
    # TEST 6: Direct delta_tau_S(tau_p, Q) diagnostic regression
    # ------------------------------------------------------------------
    print("\n=== TEST 6: Direct Q * <tau_S - tau_p>(tau_p, Q) scaling diagnostic ===", flush=True)
    for sch, bk in [("E", "mean_dE_bin"), ("D", "mean_dD_bin")]:
        rows_X = []
        rows_y = []
        tbl = {}
        for Qk in ("22.0", "35.0", "44.0", "66.0", "91.2", "133.0", "189.0", "206.0"):
            Q = float(Qk)
            arr = mig_data["baseline"][Qk][bk]
            pts = []
            for ib in range(5, 31):
                tc = ib * 0.01 + 0.005
                if tc >= 6.0 / Q and tc <= 0.305:
                    y_val = Q * arr[ib]  # in GeV
                    rows_X.append([1.0, tc, 1.0 / (Q * tc)])
                    rows_y.append(y_val)
                    if ib in (6, 10, 14, 20, 28):
                        pts.append((tc, y_val))
            tbl[Qk] = pts
        X = np.array(rows_X)
        y = np.array(rows_y)
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        pred = X @ beta
        rms = float(np.sqrt(np.mean((y - pred)**2)))
        # Also constant-only fit Q*dt = c0
        c0_only = float(np.mean(y))
        rms0 = float(np.sqrt(np.mean((y - c0_only)**2)))
        all_res["test6_delta_tau_diag"][sch] = {
            "fit_c0_plus_c1_tau_plus_c2_invQtau": {"c0_GeV": float(beta[0]), "c1_GeV": float(beta[1]), "c2_GeV2": float(beta[2]), "rms_GeV": rms},
            "fit_const_only": {"c0_GeV": c0_only, "rms_GeV": rms0},
            "sample_Q_dt_GeV": tbl,
        }
        print(f"  {sch}: Q*dt = {beta[0]:.4f} + {beta[1]:+.4f}*tau + {beta[2]:+.4f}/(Q*tau) GeV  "
              f"(RMS={rms:.4f} vs const {c0_only:.4f} RMS={rms0:.4f})", flush=True)

    out_path = DATA / "fit_results.json"
    with open(out_path, "w") as f:
        json.dump(all_res, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nWROTE {out_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
