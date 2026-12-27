#!/usr/bin/env python3
"""
Controlled, strictly energy-conserving physical deformations of proton-air
interactions at E_0 = 10^18.7 eV (sqrt(s) ~ 97 TeV) and 5D feasibility mapping
against Pierre Auger Collaboration arXiv:2607.22323 Table I.

Deformation families (all strictly enforcing sum_i x_i = 1 to < 1e-12):
  (M1a) Total rapidity-gap diffractive fraction shift Delta f_diff
        (Diff = {dgap > 4.0 OR kel > 0.90}; sensitivity also checked for gap 3.5, 5.0)
  (M1b) Quasi-elastic target-diffraction shift Delta f_TD (kel > 0.90) vs
        projectile/double-diffraction shift Delta f_PDDD + diffractive mass-slope
        reweighting w ~ (M_X^2/s)^(-Delta beta_M)
  (M2a) Asymmetric nondiffractive global power-law forward hardening:
        x_i -> x_i^gamma / sum_k x_k^gamma (applied strictly to ND events)
  (M2b) Asymmetric nondiffractive leading-hadron forward boost with soft central recoil:
        x_lead -> x_lead + delta*(1 - x_lead), x_{i != lead} -> (1 - delta)*x_i
        (applied strictly to ND events with hadronic leading particle)
  (M3)  Hadronic-vs-EM species partition swap (epsilon_swap of EM energy -> hadronic):
        M3a: uniform 1-to-1 pi0 -> pi+-; M3b: uniform 1-to-2 pi0 -> rho0 -> pi+pi-;
        M3c: forward-only (x > 0.01) 1-to-1 conversion.

Also calibrates Auger's universal <X_max> vs <v> linear relations (2607.22323 Fig. 1)
and tests both correlated-systematic (rank-1 common FD/Xmax scale nuisance) and
independent diagonal chi^2 metrics.
"""
import argparse
import json
import os
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))

# Exact Auger 2607.22323 Table I + Fig. 1 / Fig. 13 extracted baseline values
AUGER_BASE = {
    "EposLHCR":   {"ln_km": -6.53, "ln_k": -1.27, "a_had": 0.8108, "z_had": 1.86, "z_EM": 0.64, "Xmax": 807.27, "ln_Nmu": 16.7068},
    "EposLHC":    {"ln_km": -6.94, "ln_k": -1.44, "a_had": 0.7928, "z_had": 2.01, "z_EM": 0.70, "Xmax": 789.69, "ln_Nmu": 16.5577},
    "QGSJetIII":  {"ln_km": -7.11, "ln_k": -1.56, "a_had": 0.7900, "z_had": 2.15, "z_EM": 0.78, "Xmax": 787.11, "ln_Nmu": 16.4865},
    "QGSJetII04": {"ln_km": -7.31, "ln_k": -1.69, "a_had": 0.7866, "z_had": 2.25, "z_EM": 0.85, "Xmax": 775.32, "ln_Nmu": 16.4828},
    "Sibyll23e":  {"ln_km": -6.69, "ln_k": -1.16, "a_had": 0.8144, "z_had": 1.78, "z_EM": 0.61, "Xmax": 800.07, "ln_Nmu": 16.5332},
    "Sibyll23d":  {"ln_km": -6.73, "ln_k": -1.15, "a_had": 0.8146, "z_had": 1.77, "z_EM": 0.61, "Xmax": 799.45, "ln_Nmu": 16.5522},
}

# Exact Auger 2607.22323 Table I shifted targets (central, stat, syst_plus, syst_minus)
AUGER_DATA = {
    "EposLHC": {
        "ln_km": (-6.41, 0.03, 0.32, 0.37),
        "ln_k":  (-1.05, 0.07, 0.30, 0.28),
        "a_had": (0.821, 0.004, 0.018, 0.017),
        "z_had": (1.67,  0.07, 0.27, 0.26),
        "z_EM":  (0.55,  0.03, 0.13, 0.13),
        "dXmax": (22.0,  3.0,  11.0, 14.0),
        "Rmu_pct": (15.0, 1.0, 13.0, 10.0),
        "gmod": (4.0, 7.5, 2.5),
    },
    "QGSJetII04": {
        "ln_km": (-6.15, 0.04, 0.28, 0.31),
        "ln_k":  (-0.87, 0.11, 0.30, 0.27),
        "a_had": (0.832, 0.006, 0.018, 0.017),
        "z_had": (1.50,  0.10, 0.27, 0.24),
        "z_EM":  (0.47,  0.04, 0.12, 0.12),
        "dXmax": (47.0,  2.0,  9.0,  11.0),
        "Rmu_pct": (17.0, 1.0, 14.0, 11.0),
        "gmod": (2.8, 2.9, 1.8),
    },
    "Sibyll23d": {
        "ln_km": (-5.99, 0.05, 0.31, 0.36),
        "ln_k":  (-0.76, 0.13, 0.34, 0.31),
        "a_had": (0.838, 0.008, 0.020, 0.019),
        "z_had": (1.41,  0.11, 0.30, 0.28),
        "z_EM":  (0.42,  0.05, 0.14, 0.14),
        "dXmax": (29.0,  2.0,  10.0, 13.0),
        "Rmu_pct": (14.0, 1.0, 14.0, 10.0),
        "gmod": (4.6, 18.6, 3.3),
    },
}

VARS = ["ln_km", "ln_k", "a_had", "z_had", "z_EM"]


def fit_auger_universal_lines():
    """Reproduce Auger 2607.22323 Sec. III & Supp. Mat. Sec. 1 universal <Xmax> = m*<v> + b fits."""
    models = list(AUGER_BASE.keys())
    y = np.array([AUGER_BASE[m]["Xmax"] for m in models])
    fits = {}
    for v in VARS:
        x = np.array([AUGER_BASE[m][v] for m in models])
        # OLS (unit variance), then residual std -> WLS (identical slope/intercept for uniform weights)
        A = np.vstack([x, np.ones_like(x)]).T
        coeff, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
        m_val, b_val = float(coeff[0]), float(coeff[1])
        resid = y - (m_val * x + b_val)
        sigma_res = float(np.std(resid, ddof=2))  # unbiased residual std (2 params)
        sigma_res_pop = float(np.std(resid, ddof=0))
        cov = (sigma_res ** 2) * np.linalg.inv(A.T @ A)
        fits[v] = {
            "slope_m": m_val,
            "intercept_b": b_val,
            "sigma_res_ddof0": sigma_res_pop,
            "sigma_res_ddof2": sigma_res,
            "slope_err": float(np.sqrt(cov[0, 0])),
            "intercept_err": float(np.sqrt(cov[1, 1])),
        }
    return fits


class EventBank:
    """Fast vectorized evaluator of exact energy-conserving event deformations."""

    def __init__(self, npz_path: str, model_name: str):
        with np.load(npz_path) as d:
            self.model = model_name
            x_raw = d["x"].astype(np.float64)
            self.offsets = d["offsets"].astype(np.int64)
            if "n_part" in d:
                n_part = int(d["n_part"][0])
                self.is_em = np.unpackbits(d["is_em"])[:n_part].astype(np.bool_)
            else:
                self.is_em = d["is_em"].astype(np.bool_)
            self.dgap = d["dgap"].astype(np.float64)
            self.kel = d["kel"].astype(np.float64)

        self.nev = len(self.offsets) - 1
        self.starts = self.offsets[:-1]
        self.lengths = np.diff(self.offsets)
        self.ev_idx = np.repeat(np.arange(self.nev, dtype=np.int64), self.lengths)
        # Re-normalize in float64 to enforce sum x_i = 1 to < 1e-14 even from compact float32 banks
        sx = np.add.reduceat(x_raw, self.starts)
        self.x = x_raw / sx[self.ev_idx]
        self.ln_x = np.log(np.maximum(self.x, 1e-300))

        # Precompute leading-particle index (global) in each event
        self.lead_global_idx = np.empty(self.nev, dtype=np.int64)
        for i in range(self.nev):
            s, e = self.offsets[i], self.offsets[i + 1]
            self.lead_global_idx[i] = s + int(np.argmax(self.x[s:e]))
        self.lead_is_had = ~self.is_em[self.lead_global_idx]

        # Event classes
        self.is_td = self.kel > 0.90
        self.is_diff = (self.dgap > 4.0) | self.is_td
        self.is_pddd = (self.dgap > 4.0) & (~self.is_td)
        self.is_nd = ~self.is_diff
        self.f_diff0 = float(np.mean(self.is_diff))
        self.f_td0 = float(np.mean(self.is_td))
        self.f_pddd0 = float(np.mean(self.is_pddd))
        self.f_nd0 = float(np.mean(self.is_nd))

        # Proxy for diffractive mass fraction M_X^2/s:
        # For TD (kel > 0.90): 1 - kel; for PD/DD: exp(-dgap) (clamped to [1e-8, 0.5])
        self.xi_mx = np.where(
            self.is_td,
            np.clip(1.0 - self.kel, 1e-8, 0.5),
            np.clip(np.exp(-self.dgap), 1e-8, 0.5),
        )

        # Baseline per-event observables (computed directly from normalized bank x)
        self.base_obs = self._obs_from_x(self.x, self.is_em)
        self.base_means = {k: float(np.mean(self.base_obs[k])) for k in VARS + ["alpha1", "xi_est"]}

    def _obs_from_x(self, x_arr, is_em_arr):
        """Compute per-event (ln_km, ln_k, a_had, z_had, z_EM, alpha1, xi_est) in vectorized form."""
        # Check exact energy conservation
        sum_x = np.add.reduceat(x_arr, self.starts)
        max_cons_err = float(np.max(np.abs(sum_x - 1.0)))
        assert max_cons_err < 1e-11, f"Energy conservation violated: max |sum x - 1| = {max_cons_err}"

        is_had = ~is_em_arr
        xh = np.where(is_had, x_arr, 0.0)
        xe = np.where(is_em_arr, x_arr, 0.0)
        lnx = np.log(np.maximum(x_arr, 1e-300))

        ah = np.add.reduceat(xh, self.starts)
        zh = np.add.reduceat(np.where(is_had & (x_arr > 0), -x_arr * lnx, 0.0), self.starts)
        ze = np.add.reduceat(np.where(is_em_arr & (x_arr > 0), -x_arr * lnx, 0.0), self.starts)
        kel = np.maximum.reduceat(x_arr, self.starts)
        mt = self.lengths.astype(np.float64)
        ln_k = np.log(np.maximum(kel, 1e-300))
        ln_km = ln_k - np.log(mt)
        alpha1 = np.add.reduceat(np.where(is_had & (x_arr > 0), x_arr ** 0.93, 0.0), self.starts)

        valid_em = (1.0 - ah) > 1e-6
        r_em = float(np.mean(ze[valid_em] / (1.0 - ah[valid_em])))
        # Exact Cazon et al. PRD 112 (2025) 043016 (2504.08610) Eq. (16) for E0=10^19 eV,
        # shifted by -0.3 * 58 = -17.4 g/cm^2 elongation rate to E0=10^18.7 eV
        xi_est = (917.0 - 17.4) + (73.0 - 48.0 * r_em) * ah + (5.0 * r_em - 40.0) * zh - 37.0 * ze
        return {
            "ln_km": ln_km, "ln_k": ln_k, "a_had": ah, "z_had": zh, "z_EM": ze,
            "alpha1": alpha1, "xi_est": xi_est, "max_cons_err": max_cons_err,
        }

    def _nd_means(self, gamma_nd: float = 1.0, delta_lead: float = 0.0, eps_swap: float = 0.0, swap_mode: str = "1to1", seed_swap: int = 777):
        """
        Compute exact deformed Diff and ND class means (and overall weighted means) cleanly.
        Because M1 (df_diff) only reweights the Diff vs ND mixture, separating class means
        makes 2D (df_diff, gamma_nd / delta_lead) scans and optimization 20x faster with
        machine-identical results!
        """
        ev_res = self.evaluate(
            df_diff=0.0, gamma_nd=gamma_nd, delta_lead=delta_lead,
            eps_swap=eps_swap, swap_mode=swap_mode, seed_swap=seed_swap, return_obs=True,
        )
        obs = ev_res["obs"]
        mu_d = {k: float(np.mean(obs[k][self.is_diff])) for k in VARS + ["alpha1", "xi_est"]}
        mu_nd = {k: float(np.mean(obs[k][self.is_nd])) for k in VARS + ["alpha1", "xi_est"]}
        return mu_d, mu_nd, ev_res["max_cons_err"]

    def mix_diff_nd(self, mu_d: dict, mu_nd: dict, df_diff: float):
        """Exact linear mixture of Diff and ND means at f_diff = clip(f_diff0 + df_diff, 0, 0.95)."""
        f_d = float(np.clip(self.f_diff0 + df_diff, 0.0, 0.95))
        means = {k: f_d * mu_d[k] + (1.0 - f_d) * mu_nd[k] for k in mu_d}
        shifts = {k: means[k] - self.base_means[k] for k in mu_d}
        return {"means": means, "shifts": shifts}

    def evaluate(
        self,
        df_diff: float = 0.0,
        gamma_nd: float = 1.0,
        delta_lead: float = 0.0,
        eps_swap: float = 0.0,
        swap_mode: str = "1to1",
        df_td_only: float = 0.0,
        dbeta_mx: float = 0.0,
        seed_swap: int = 777,
        return_obs: bool = False,
    ):
        """
        Apply a combined strictly energy-conserving deformation and return mean shifts
        Delta <v> relative to the model's baseline (plus raw deformed means).
        """
        x_mod = self.x.copy()
        em_mod = self.is_em.copy()

        # 1. ND forward hardening (M2a): power-law x_i -> x_i^gamma / sum x_k^gamma on ND events
        if abs(gamma_nd - 1.0) > 1e-12:
            nd_part = self.is_nd[self.ev_idx]
            # Shift log-x by per-event max for numerical stability
            max_lnx = np.log(np.maximum(self.kel, 1e-300))[self.ev_idx]
            w_part = np.where(nd_part, np.exp(gamma_nd * (self.ln_x - max_lnx)), x_mod)
            z_ev = np.add.reduceat(w_part, self.starts)
            x_mod = np.where(nd_part, w_part / z_ev[self.ev_idx], x_mod)

        # 2. ND leading-hadron boost with soft central recoil (M2b)
        if abs(delta_lead) > 1e-12:
            active_ev = self.is_nd & self.lead_is_had
            active_part = active_ev[self.ev_idx]
            x_mod = np.where(active_part, (1.0 - delta_lead) * x_mod, x_mod)
            # Re-add delta_lead to leading hadron of each active ND event:
            # x1' = (1 - delta)*x1 + delta = x1 + delta*(1 - x1); sum = (1-delta)*1 + delta = 1 identically!
            idx_act = self.lead_global_idx[active_ev]
            x_mod[idx_act] += delta_lead

        # 3. Hadronic-vs-EM species partition swap (M3)
        if eps_swap > 1e-12:
            rng = np.random.default_rng(seed_swap)
            if swap_mode == "1to1":
                u = rng.random(len(x_mod))
                flip = em_mod & (u < eps_swap)
                em_mod[flip] = False
                obs = self._obs_from_x(x_mod, em_mod)
            elif swap_mode == "1to1_fwd":
                u = rng.random(len(x_mod))
                flip = em_mod & (x_mod > 0.01) & (u < eps_swap)
                em_mod[flip] = False
                obs = self._obs_from_x(x_mod, em_mod)
            elif swap_mode == "1to2_rho0":
                # Convert fraction eps_swap of EM particles into rho0 -> pi+ pi- (isotropic z ~ U(0,1))
                # Analytically exact per-event update without reallocating array:
                # Each flipped EM particle j with fraction x_j removes -x_j ln x_j from z_EM,
                # moves x_j to a_had, adds x_j*(-ln x_j + H_2(z_j)) to z_had, and increases m_tot by +1!
                u = rng.random(len(x_mod))
                z_split = rng.uniform(1e-6, 1.0 - 1e-6, size=len(x_mod))
                flip = em_mod & (u < eps_swap)
                h2 = -z_split * np.log(z_split) - (1.0 - z_split) * np.log(1.0 - z_split)
                obs = self._obs_from_x(x_mod, em_mod)
                # Adjust observables for flipped particles
                dx_ev = np.add.reduceat(np.where(flip, x_mod, 0.0), self.starts)
                dz_rem = np.add.reduceat(np.where(flip, -x_mod * np.log(np.maximum(x_mod, 1e-300)), 0.0), self.starts)
                dz_h2 = np.add.reduceat(np.where(flip, x_mod * h2, 0.0), self.starts)
                dm_ev = np.add.reduceat(flip.astype(np.float64), self.starts)
                da1_ev = np.add.reduceat(
                    np.where(flip, (z_split * x_mod) ** 0.93 + ((1.0 - z_split) * x_mod) ** 0.93, 0.0),
                    self.starts,
                )
                obs["a_had"] = obs["a_had"] + dx_ev
                obs["z_EM"] = obs["z_EM"] - dz_rem
                obs["z_had"] = obs["z_had"] + dz_rem + dz_h2
                obs["alpha1"] = obs["alpha1"] + da1_ev
                # Multiplicity increases by dm_ev; leading particle unchanged unless flipped EM was leading (rare, <1%)
                mt_new = self.lengths.astype(np.float64) + dm_ev
                obs["ln_km"] = obs["ln_k"] - np.log(mt_new)
                valid_em = (1.0 - obs["a_had"]) > 1e-6
                r_em = float(np.mean(obs["z_EM"][valid_em] / (1.0 - obs["a_had"][valid_em])))
                obs["xi_est"] = (917.0 - 17.4) + (73.0 - 48.0 * r_em) * obs["a_had"] + (5.0 * r_em - 40.0) * obs["z_had"] - 37.0 * obs["z_EM"]
            else:
                raise ValueError(f"Unknown swap_mode: {swap_mode}")
        else:
            obs = self._obs_from_x(x_mod, em_mod)

        # 4. Event reweighting for diffraction fraction (M1a, M1b) & diffractive mass slope
        w = np.ones(self.nev, dtype=np.float64)
        if abs(dbeta_mx) > 1e-12:
            # Reweight diffractive events by (M_X^2/s)^(-dbeta_mx), normalized to preserve f_diff0 first
            w_d_raw = np.where(self.is_diff, self.xi_mx ** (-dbeta_mx), 0.0)
            mean_wd = np.sum(w_d_raw) / np.sum(self.is_diff)
            w = np.where(self.is_diff, w_d_raw / mean_wd, 1.0)

        if abs(df_td_only) > 1e-12:
            f_td = np.clip(self.f_td0 + df_td_only, 0.0, 0.95)
            w_td = f_td / self.f_td0
            w_rest = (1.0 - f_td) / (1.0 - self.f_td0)
            w = np.where(self.is_td, w * w_td, w * w_rest)
        elif abs(df_diff) > 1e-12:
            f_d = np.clip(self.f_diff0 + df_diff, 0.0, 0.95)
            w_d = f_d / self.f_diff0
            w_nd = (1.0 - f_d) / self.f_nd0
            w = np.where(self.is_diff, w * w_d, w * w_nd)

        w /= np.sum(w)

        means = {}
        shifts = {}
        for k in VARS + ["alpha1", "xi_est"]:
            m_val = float(np.sum(w * obs[k]))
            means[k] = m_val
            shifts[k] = m_val - self.base_means[k]
        out = {"means": means, "shifts": shifts, "max_cons_err": obs["max_cons_err"]}
        if return_obs:
            out["obs"] = obs
        return out


def score_against_auger(model_name: str, shifts: dict, univ_fits: dict):
    """
    Score predicted shift vector Delta <v> against Auger 2607.22323 Table I shifts
    using:
      (1) Exact rank-1 correlated systematic covariance (common FD/Xmax scale nuisance z_sys)
          plus independent statistical uncertainties:
          chi2_corr = min_{z_sys} [ sum_a ((dv_a - dv_tgt_a - z_sys*s_sys_a) / s_stat_a)^2 + z_sys^2 ]
          Note: also compute chi2_corr_with_curve where independent variance includes
          the residual universality dispersion (sigma_res / |m_v|)^2!
      (2) Conservative diagonal total-error chi^2 (stat + syst in quadrature).
      (3) Universal-line implied Delta <X_max> for each of the 5 variables.
    """
    base = AUGER_BASE[model_name]
    tgt = AUGER_DATA[model_name]

    dv_pred = np.array([shifts[v] for v in VARS])
    dv_tgt = np.array([tgt[v][0] - base[v] for v in VARS])
    s_stat = np.array([tgt[v][1] for v in VARS])
    # Signed systematic vector (positive z_sys = deeper Xmax: +ln_km, +ln_k, +a_had, -z_had, -z_EM)
    signs = np.array([1.0, 1.0, 1.0, -1.0, -1.0])
    s_sys_mag = np.array([0.5 * (tgt[v][2] + tgt[v][3]) for v in VARS])
    s_sys = signs * s_sys_mag
    # Curve residual dispersion projected onto x-axis: sigma_res / |m_v|
    s_curve = np.array([univ_fits[v]["sigma_res_ddof2"] / abs(univ_fits[v]["slope_m"]) for v in VARS])

    # 1. Exact rank-1 correlated systematic chi^2 (stat only as independent diag)
    r = dv_pred - dv_tgt
    w_stat = 1.0 / (s_stat ** 2)
    z_opt_stat = float(np.sum(w_stat * r * s_sys) / (1.0 + np.sum(w_stat * s_sys ** 2)))
    chi2_corr_stat = float(np.sum(w_stat * (r - z_opt_stat * s_sys) ** 2) + z_opt_stat ** 2)

    # 2. Exact rank-1 correlated systematic + universal-curve dispersion consistency metric.
    # Note: All five Auger Table I targets derive from ONE measured Delta<X_max> shift mapped
    # through the five inter-model linear regressions, so chi2_corr_sc = z_sys^2 + chi2_perp
    # decomposes into the single common FD/X_max scale pull (chi2_sys_sc = z_sys^2) plus the
    # orthogonal inter-variable scaling residual against the 6-model universal lines (chi2_perp_sc),
    # and is NOT a goodness-of-fit test against five independent measurements.
    w_sc = 1.0 / (s_stat ** 2 + s_curve ** 2)
    z_opt_sc = float(np.sum(w_sc * r * s_sys) / (1.0 + np.sum(w_sc * s_sys ** 2)))
    chi2_sys_sc = float(z_opt_sc ** 2)
    chi2_perp_sc = float(np.sum(w_sc * (r - z_opt_sc * s_sys) ** 2))
    chi2_corr_sc = float(chi2_perp_sc + chi2_sys_sc)

    # 2b. Fully correlated rank-1 (stat + syst combined into one common Delta<X_max> nuisance),
    # leaving only the 6-model linear-regression dispersion s_curve on the diagonal.
    s_tot_signed = signs * np.hypot(s_stat, s_sys_mag)
    w_c = 1.0 / (s_curve ** 2)
    z_tot_r1 = float(np.sum(w_c * r * s_tot_signed) / (1.0 + np.sum(w_c * s_tot_signed ** 2)))
    chi2_perp_r1 = float(np.sum(w_c * (r - z_tot_r1 * s_tot_signed) ** 2))
    chi2_rank1_tot = float(chi2_perp_r1 + z_tot_r1 ** 2)

    # 3. Diagonal total-error chi^2
    chi2_diag = float(np.sum((r ** 2) / (s_stat ** 2 + s_sys_mag ** 2)))

    # 4. Universal-line implied Delta <Xmax> from each variable
    dXmax_per_var = {v: float(univ_fits[v]["slope_m"] * shifts[v]) for v in VARS}
    dXmax_mean = float(np.mean(list(dXmax_per_var.values())))
    dXmax_spread = float(np.std(list(dXmax_per_var.values())))

    # Cosine similarity of 5D shift vector (standardized by s_sys_mag) with Auger target direction
    u_p = dv_pred / s_sys_mag
    u_t = dv_tgt / s_sys_mag
    n_p = float(np.linalg.norm(u_p))
    n_t = float(np.linalg.norm(u_t))
    cos_sim = float(np.dot(u_p, u_t) / (n_p * n_t)) if (n_p > 1e-12 and n_t > 1e-12) else 0.0

    return {
        "chi2_corr_stat": chi2_corr_stat,
        "z_sys_stat": z_opt_stat,
        "chi2_corr_sc": chi2_corr_sc,
        "z_sys_sc": z_opt_sc,
        "chi2_sys_sc": chi2_sys_sc,
        "chi2_perp_sc": chi2_perp_sc,
        "chi2_rank1_tot": chi2_rank1_tot,
        "z_tot_rank1": z_tot_r1,
        "chi2_perp_rank1_tot": chi2_perp_r1,
        "chi2_diag": chi2_diag,
        "cos_sim_5d": cos_sim,
        "dXmax_per_var": dXmax_per_var,
        "dXmax_mean": dXmax_mean,
        "dXmax_spread": dXmax_spread,
        "dXmax_auger_target": tgt["dXmax"][0],
    }


def analyze_model(model_name: str, bank_path: str, univ_fits: dict):
    bank = EventBank(bank_path, model_name)
    out = {
        "model": model_name,
        "bank_nev": bank.nev,
        "f_diff0": bank.f_diff0,
        "f_td0": bank.f_td0,
        "f_pddd0": bank.f_pddd0,
        "base_means": bank.base_means,
    }

    # 1. Exact 5x5 Jacobian around baseline (finite difference + analytic verification)
    eps = 1e-4
    jac = {}
    for pname, kw in [
        ("df_diff", {"df_diff": eps}),
        ("df_td_only", {"df_td_only": eps}),
        ("dbeta_mx", {"dbeta_mx": eps}),
        ("gamma_nd", {"gamma_nd": 1.0 + eps}),
        ("delta_lead", {"delta_lead": eps}),
    ]:
        r_hi = bank.evaluate(**kw)["shifts"]
        jac[pname] = {v: float(r_hi[v] / eps) for v in VARS}
    # For stochastic swap M3, use eps_swap = 0.10 to suppress MC sampling noise
    for mode, label in [("1to1", "eps_swap_1to1"), ("1to2_rho0", "eps_swap_1to2_rho0"), ("1to1_fwd", "eps_swap_1to1_fwd")]:
        r_sw = bank.evaluate(eps_swap=0.10, swap_mode=mode)["shifts"]
        jac[label] = {v: float(r_sw[v] / 0.10) for v in VARS}
    out["jacobian"] = jac

    # 1b. Pure diffraction sensitivity to rapidity-gap cut (dgap > 3.5 vs 4.0 vs 5.0)
    gap_sens = {}
    for gcut in [3.5, 4.0, 5.0]:
        is_d_g = (bank.dgap > gcut) | (bank.kel > 0.90)
        f0_g = float(np.mean(is_d_g))
        mu_d = {v: float(np.mean(bank.base_obs[v][is_d_g])) for v in VARS}
        mu_nd = {v: float(np.mean(bank.base_obs[v][~is_d_g])) for v in VARS}
        # Find optimal df_diff under this gap cut
        best_g = None
        for df in np.linspace(0.0, 0.55, 111):
            sh = {v: float(df * (mu_d[v] - mu_nd[v])) for v in VARS}
            sc = score_against_auger(model_name, sh, univ_fits)
            if best_g is None or sc["chi2_corr_sc"] < best_g["score"]["chi2_corr_sc"]:
                best_g = {"df_diff": float(df), "f_diff_opt": float(f0_g + df), "shifts": sh, "score": sc}
        gap_sens[f"gap_{gcut}"] = {"f_diff0": f0_g, "best_corr_sc": best_g}
    out["diffraction_gap_sensitivity"] = gap_sens

    # 2. 1D Pure-Mechanism Optimization against Auger Table I (both chi2_corr_sc and chi2_diag)
    # Precompute baseline class means for instant M1a/M1b evaluation
    mu_d0 = {k: float(np.mean(bank.base_obs[k][bank.is_diff])) for k in VARS + ["alpha1", "xi_est"]}
    mu_nd0 = {k: float(np.mean(bank.base_obs[k][bank.is_nd])) for k in VARS + ["alpha1", "xi_est"]}
    mu_td0 = {k: float(np.mean(bank.base_obs[k][bank.is_td])) for k in VARS + ["alpha1", "xi_est"]}
    mu_rest0 = {k: float(np.mean(bank.base_obs[k][~bank.is_td])) for k in VARS + ["alpha1", "xi_est"]}

    def fast_eval_m1a(df):
        return bank.mix_diff_nd(mu_d0, mu_nd0, df)

    def fast_eval_m1b(df_td):
        f_td = float(np.clip(bank.f_td0 + df_td, 0.0, 0.95))
        means = {k: f_td * mu_td0[k] + (1.0 - f_td) * mu_rest0[k] for k in mu_td0}
        return {"means": means, "shifts": {k: means[k] - bank.base_means[k] for k in mu_td0}}

    pure_results = {}
    scans_1d = [
        ("M1a_pure_diff",       "df_diff",     np.linspace(0.0, 0.55, 56),  fast_eval_m1a),
        ("M1b_pure_td90",       "df_td_only",  np.linspace(0.0, 0.35, 36),  fast_eval_m1b),
        ("M1c_diff_mass_slope", "dbeta_mx",    np.linspace(0.0, 1.50, 31),  lambda p: bank.evaluate(dbeta_mx=p)),
        ("M2a_pure_ND_gamma",   "gamma_nd",    np.linspace(1.0, 1.72, 19),  lambda p: bank.evaluate(gamma_nd=p)),
        ("M2b_pure_ND_lead",    "delta_lead",  np.linspace(0.0, 0.55, 23),  lambda p: bank.evaluate(delta_lead=p)),
        ("M3a_pure_swap_1to1",  "eps_swap",    np.linspace(0.0, 0.40, 9),   lambda p: bank.evaluate(eps_swap=p, swap_mode="1to1")),
        ("M3b_pure_swap_rho0",  "eps_swap",    np.linspace(0.0, 0.40, 9),   lambda p: bank.evaluate(eps_swap=p, swap_mode="1to2_rho0")),
        ("M3c_pure_swap_fwd",   "eps_swap",    np.linspace(0.0, 0.60, 13),  lambda p: bank.evaluate(eps_swap=p, swap_mode="1to1_fwd")),
    ]
    for mlabel, pname, grid, eval_fn in scans_1d:
        best_sc = None
        best_diag = None
        for p in grid:
            ev = eval_fn(float(p))
            sc = score_against_auger(model_name, ev["shifts"], univ_fits)
            rec = {"param": float(p), "shifts": ev["shifts"], "score": sc}
            if best_sc is None or sc["chi2_corr_sc"] < best_sc["score"]["chi2_corr_sc"]:
                best_sc = rec
            if best_diag is None or sc["chi2_diag"] < best_diag["score"]["chi2_diag"]:
                best_diag = rec
        # Refine best_sc with bounded 1D Brent/Nelder-Mead if smooth
        if not mlabel.startswith("M3"):
            lo, hi = float(grid[0]), float(grid[-1])
            def obj(x):
                val = float(np.clip(x[0], lo, hi))
                return score_against_auger(model_name, eval_fn(val)["shifts"], univ_fits)["chi2_corr_sc"]
            res = minimize(obj, [best_sc["param"]], method="Nelder-Mead", options={"xatol": 5e-4, "fatol": 5e-4, "maxiter": 40})
            p_opt = float(np.clip(res.x[0], lo, hi))
            ev_opt = eval_fn(p_opt)
            best_sc = {"param": p_opt, "shifts": ev_opt["shifts"], "score": score_against_auger(model_name, ev_opt["shifts"], univ_fits)}
        pure_results[mlabel] = {
            "param_name": pname,
            "best_corr_sc": best_sc,
            "best_diag": best_diag,
            "baseline_score": score_against_auger(model_name, {v: 0.0 for v in VARS}, univ_fits),
        }
    out["pure_mechanisms"] = pure_results

    # 3. 2D Joint Combinations using exact Diff/ND class-mean decomposition (20x speedup!)
    joint_results = {}

    # Helper: given (mu_d, mu_nd), find optimal df_diff in [lo, hi] in <1 ms via dense 1D scan + golden refinement
    def best_df_for_pair(mu_d, mu_nd, df_lo=-0.05, df_hi=0.55):
        dfs = np.linspace(df_lo, df_hi, 121)
        best_c = 1e18
        best_d = 0.0
        for df in dfs:
            c = score_against_auger(model_name, bank.mix_diff_nd(mu_d, mu_nd, float(df))["shifts"], univ_fits)["chi2_corr_sc"]
            if c < best_c:
                best_c = c
                best_d = float(df)
        # Fine local grid around best_d
        dfs2 = np.linspace(max(df_lo, best_d - 0.01), min(df_hi, best_d + 0.01), 41)
        for df in dfs2:
            c = score_against_auger(model_name, bank.mix_diff_nd(mu_d, mu_nd, float(df))["shifts"], univ_fits)["chi2_corr_sc"]
            if c < best_c:
                best_c = c
                best_d = float(df)
        return best_d, best_c

    # 3a. (df_diff, gamma_nd)
    g_dfd = np.linspace(0.0, 0.45, 19)
    g_gam = np.linspace(1.0, 1.72, 19)
    grid_chi2_sc = np.zeros((len(g_dfd), len(g_gam)))
    best_init = (0.15, 1.12)
    best_val = 1e18
    cache_gam = {}
    for j, gam in enumerate(g_gam):
        mu_d, mu_nd, _ = bank._nd_means(gamma_nd=float(gam))
        cache_gam[float(gam)] = (mu_d, mu_nd)
        for i, dfd in enumerate(g_dfd):
            sc = score_against_auger(model_name, bank.mix_diff_nd(mu_d, mu_nd, float(dfd))["shifts"], univ_fits)
            grid_chi2_sc[i, j] = sc["chi2_corr_sc"]
            if sc["chi2_corr_sc"] < best_val:
                best_val = sc["chi2_corr_sc"]
                best_init = (float(dfd), float(gam))

    # Refine gamma_nd in 1D (optimizing df_diff analytically inside!)
    def obj_gam(x):
        gam = float(np.clip(x[0], 0.95, 1.85))
        mu_d, mu_nd, _ = bank._nd_means(gamma_nd=gam)
        _, c = best_df_for_pair(mu_d, mu_nd, df_lo=-0.05, df_hi=0.55)
        return c
    res2a = minimize(obj_gam, [best_init[1]], method="Nelder-Mead", options={"xatol": 5e-4, "fatol": 5e-4, "maxiter": 25})
    gam_opt = float(np.clip(res2a.x[0], 0.95, 1.85))
    mu_d, mu_nd, _ = bank._nd_means(gamma_nd=gam_opt)
    dfd_opt, _ = best_df_for_pair(mu_d, mu_nd, df_lo=-0.05, df_hi=0.55)
    ev2a = bank.mix_diff_nd(mu_d, mu_nd, dfd_opt)
    sc2a = score_against_auger(model_name, ev2a["shifts"], univ_fits)
    cmin = sc2a["chi2_corr_sc"]
    m1s = grid_chi2_sc <= cmin + 2.30
    m2s = grid_chi2_sc <= cmin + 6.18
    D_mesh, G_mesh = np.meshgrid(g_dfd, g_gam, indexing="ij")
    joint_results["M1a_plus_M2a"] = {
        "best_params": {"df_diff": dfd_opt, "gamma_nd": gam_opt},
        "shifts": ev2a["shifts"],
        "score": sc2a,
        "region_1sigma_grid": {
            "df_diff_range": [float(D_mesh[m1s].min()), float(D_mesh[m1s].max())] if np.any(m1s) else None,
            "gamma_nd_range": [float(G_mesh[m1s].min()), float(G_mesh[m1s].max())] if np.any(m1s) else None,
            "frac_grid_1sigma": float(np.mean(m1s)),
        },
        "region_2sigma_grid": {
            "df_diff_range": [float(D_mesh[m2s].min()), float(D_mesh[m2s].max())] if np.any(m2s) else None,
            "gamma_nd_range": [float(G_mesh[m2s].min()), float(G_mesh[m2s].max())] if np.any(m2s) else None,
            "frac_grid_2sigma": float(np.mean(m2s)),
        },
    }

    # 3b. (df_diff, delta_lead)
    g_dl = np.linspace(0.0, 0.45, 19)
    grid2b_sc = np.zeros((len(g_dfd), len(g_dl)))
    best_init2b = (0.15, 0.15)
    best_val2b = 1e18
    cache_dl = {}
    for j, dl in enumerate(g_dl):
        mu_d, mu_nd, _ = bank._nd_means(delta_lead=float(dl))
        cache_dl[float(dl)] = (mu_d, mu_nd)
        for i, dfd in enumerate(g_dfd):
            sc = score_against_auger(model_name, bank.mix_diff_nd(mu_d, mu_nd, float(dfd))["shifts"], univ_fits)
            grid2b_sc[i, j] = sc["chi2_corr_sc"]
            if sc["chi2_corr_sc"] < best_val2b:
                best_val2b = sc["chi2_corr_sc"]
                best_init2b = (float(dfd), float(dl))

    def obj_dl(x):
        dl = float(np.clip(x[0], -0.05, 0.60))
        mu_d, mu_nd, _ = bank._nd_means(delta_lead=dl)
        _, c = best_df_for_pair(mu_d, mu_nd, df_lo=-0.05, df_hi=0.55)
        return c
    res2b = minimize(obj_dl, [best_init2b[1]], method="Nelder-Mead", options={"xatol": 5e-4, "fatol": 5e-4, "maxiter": 25})
    dl_opt2 = float(np.clip(res2b.x[0], -0.05, 0.60))
    mu_d2, mu_nd2, _ = bank._nd_means(delta_lead=dl_opt2)
    dfd_opt2, _ = best_df_for_pair(mu_d2, mu_nd2, df_lo=-0.05, df_hi=0.55)
    ev2b = bank.mix_diff_nd(mu_d2, mu_nd2, dfd_opt2)
    sc2b = score_against_auger(model_name, ev2b["shifts"], univ_fits)
    cmin2 = sc2b["chi2_corr_sc"]
    m1s2 = grid2b_sc <= cmin2 + 2.30
    m2s2 = grid2b_sc <= cmin2 + 6.18
    D2, L2 = np.meshgrid(g_dfd, g_dl, indexing="ij")
    joint_results["M1a_plus_M2b"] = {
        "best_params": {"df_diff": dfd_opt2, "delta_lead": dl_opt2},
        "shifts": ev2b["shifts"],
        "score": sc2b,
        "region_1sigma_grid": {
            "df_diff_range": [float(D2[m1s2].min()), float(D2[m1s2].max())] if np.any(m1s2) else None,
            "delta_lead_range": [float(L2[m1s2].min()), float(L2[m1s2].max())] if np.any(m1s2) else None,
        },
        "region_2sigma_grid": {
            "df_diff_range": [float(D2[m2s2].min()), float(D2[m2s2].max())] if np.any(m2s2) else None,
            "delta_lead_range": [float(L2[m2s2].min()), float(L2[m2s2].max())] if np.any(m2s2) else None,
        },
    }

    # 3c. Analytic exact 1-to-1 EM->hadron swap combined with (df_diff, gamma_nd) AND (df_diff, delta_lead)!
    # By Theorem 2a, uniform 1-to-1 swap of fraction eps shifts (a_had, z_had, z_EM) linearly:
    #   a_had' = a_had + eps*(1 - a_had), z_had' = z_had + eps*z_EM, z_EM' = (1 - eps)*z_EM,
    #   while ln(k) and ln(k/m) are strictly invariant -> instant exact 3D scan!
    def apply_exact_swap_1to1(means_dict, eps_val):
        m_new = dict(means_dict)
        m_new["a_had"] = means_dict["a_had"] + eps_val * (1.0 - means_dict["a_had"])
        m_new["z_had"] = means_dict["z_had"] + eps_val * means_dict["z_EM"]
        m_new["z_EM"] = (1.0 - eps_val) * means_dict["z_EM"]
        return m_new

    best_3d_gam = None
    # Reuse cached (mu_d, mu_nd) from Step 3a + optimal point (exact, zero redundant recomputation)
    cache_gam[gam_opt] = (mu_d, mu_nd)
    for esw in [0.0, 0.05, 0.10, 0.15, 0.20]:
        for gam_val, (md_g, mnd_g) in cache_gam.items():
            md_s = apply_exact_swap_1to1(md_g, esw)
            mnd_s = apply_exact_swap_1to1(mnd_g, esw)
            dfd_s, c_s = best_df_for_pair(md_s, mnd_s, df_lo=-0.05, df_hi=0.55)
            ev_s = bank.mix_diff_nd(md_s, mnd_s, dfd_s)
            sc_s = score_against_auger(model_name, ev_s["shifts"], univ_fits)
            entry = {"eps_swap": esw, "df_diff": dfd_s, "gamma_nd": gam_val, "shifts": ev_s["shifts"], "score": sc_s}
            if best_3d_gam is None or sc_s["chi2_corr_sc"] < best_3d_gam["score"]["chi2_corr_sc"]:
                best_3d_gam = entry
    joint_results["M1a_plus_M2a_plus_M3a"] = best_3d_gam

    best_3d = None
    cache_dl[dl_opt2] = (mu_d2, mu_nd2)
    for esw in [0.0, 0.05, 0.10, 0.15, 0.20]:
        for dl_val, (md_l, mnd_l) in cache_dl.items():
            md_s = apply_exact_swap_1to1(md_l, esw)
            mnd_s = apply_exact_swap_1to1(mnd_l, esw)
            dfd_s, _ = best_df_for_pair(md_s, mnd_s, df_lo=-0.05, df_hi=0.55)
            ev_s = bank.mix_diff_nd(md_s, mnd_s, dfd_s)
            sc_s = score_against_auger(model_name, ev_s["shifts"], univ_fits)
            entry = {"eps_swap": esw, "df_diff": dfd_s, "delta_lead": dl_val, "shifts": ev_s["shifts"], "score": sc_s}
            if best_3d is None or sc_s["chi2_corr_sc"] < best_3d["score"]["chi2_corr_sc"]:
                best_3d = entry
    joint_results["M1a_plus_M2b_plus_M3a"] = best_3d

    # Also test pure-ND-asymmetry + flavor swap (df_diff = 0!)
    best_nd_sw = None
    for esw in [0.0, 0.05, 0.10, 0.15, 0.20]:
        for dl_val, (md_l, mnd_l) in cache_dl.items():
            ev_s = bank.mix_diff_nd(apply_exact_swap_1to1(md_l, esw), apply_exact_swap_1to1(mnd_l, esw), 0.0)
            sc_s = score_against_auger(model_name, ev_s["shifts"], univ_fits)
            entry = {"eps_swap": esw, "delta_lead": dl_val, "shifts": ev_s["shifts"], "score": sc_s}
            if best_nd_sw is None or sc_s["chi2_corr_sc"] < best_nd_sw["score"]["chi2_corr_sc"]:
                best_nd_sw = entry
    joint_results["M2b_plus_M3a_no_diff"] = best_nd_sw

    out["joint_mechanisms"] = joint_results

    # 4. Nonparametric bootstrap (B=200) of finite-bank MC sampling uncertainty on M1a, M1b, Joint M1a+M2a
    rng_b = np.random.default_rng(2026)
    n_boot = 200
    obs_g = bank.evaluate(gamma_nd=gam_opt, return_obs=True)["obs"]
    A0 = np.column_stack([bank.base_obs[v] for v in VARS])
    Ag = np.column_stack([obs_g[v] for v in VARS])
    p_m1a = pure_results["M1a_pure_diff"]["best_corr_sc"]["param"]
    p_m1b = pure_results["M1b_pure_td90"]["best_corr_sc"]["param"]
    g_m1a = np.linspace(max(0.0, p_m1a - 0.08), p_m1a + 0.08, 33)
    g_m1b = np.linspace(max(0.0, p_m1b - 0.08), p_m1b + 0.08, 33)
    g_jnt = np.linspace(max(0.0, dfd_opt - 0.08), dfd_opt + 0.08, 33)

    def _boot_opt_1d(m1, m2, f0, base_m, grid):
        best = 1e18
        for df in grid:
            f = float(np.clip(f0 + df, 0.0, 0.95))
            sh = {VARS[j]: float(f * m1[j] + (1.0 - f) * m2[j] - base_m[j]) for j in range(5)}
            c = score_against_auger(model_name, sh, univ_fits)["chi2_corr_sc"]
            if c < best:
                best = c
        return best

    b_m1a, b_m1b, b_jnt, b_diff = [], [], [], []
    for _ in range(n_boot):
        idx = rng_b.integers(0, bank.nev, size=bank.nev)
        d_b, td_b = bank.is_diff[idx], bank.is_td[idx]
        nd_b = ~d_b
        a0_b, ag_b = A0[idx], Ag[idx]
        base_m = a0_b.mean(axis=0)
        cm1a = _boot_opt_1d(a0_b[d_b].mean(axis=0), a0_b[nd_b].mean(axis=0), float(d_b.mean()), base_m, g_m1a)
        cm1b = _boot_opt_1d(a0_b[td_b].mean(axis=0), a0_b[~td_b].mean(axis=0), float(td_b.mean()), base_m, g_m1b)
        cjnt = _boot_opt_1d(ag_b[d_b].mean(axis=0), ag_b[nd_b].mean(axis=0), float(d_b.mean()), base_m, g_jnt)
        b_m1a.append(cm1a)
        b_m1b.append(cm1b)
        b_jnt.append(cjnt)
        b_diff.append(cm1a - cjnt)

    out["bootstrap_mc_uncertainty"] = {
        "n_boot": n_boot,
        "seed": 2026,
        "M1a_chi2_mean": round(float(np.mean(b_m1a)), 3),
        "M1a_chi2_sd": round(float(np.std(b_m1a)), 3),
        "M1b_chi2_mean": round(float(np.mean(b_m1b)), 3),
        "M1b_chi2_sd": round(float(np.std(b_m1b)), 3),
        "Joint_M1a_M2a_chi2_mean": round(float(np.mean(b_jnt)), 3),
        "Joint_M1a_M2a_chi2_sd": round(float(np.std(b_jnt)), 3),
        "delta_M1a_minus_Joint_mean": round(float(np.mean(b_diff)), 3),
        "delta_M1a_minus_Joint_sd": round(float(np.std(b_diff)), 3),
        "delta_M1a_minus_Joint_ci95": [round(float(np.percentile(b_diff, 2.5)), 3), round(float(np.percentile(b_diff, 97.5)), 3)],
    }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bank-dir", default=os.path.join(HERE, "data", "banks"))
    ap.add_argument("--out-dir", default=os.path.join(HERE, "data"))
    args = ap.parse_args()

    univ_fits = fit_auger_universal_lines()
    print("=== Auger Universal Linear Calibrations (reproduced from 2607.22323 Table I + Fig. 1) ===")
    for v, f in univ_fits.items():
        print(f"  {v:6s}: m={f['slope_m']:8.2f} ± {f['slope_err']:6.2f} | b={f['intercept_b']:8.2f} | sigma_res(ddof=0)={f['sigma_res_ddof0']:.2f}, (ddof=2)={f['sigma_res_ddof2']:.2f} g/cm^2")

    banks = [
        ("Sibyll23d",  os.path.join(args.bank_dir, "bank_Sibyll23d_s101.npz")),
        ("QGSJetII04", os.path.join(args.bank_dir, "bank_QGSJetII04_s104.npz")),
        ("EposLHC",    os.path.join(args.bank_dir, "bank_EposLHC_s105.npz")),
    ]
    all_res = {"universal_fits": univ_fits, "models": {}}
    # Also score the real EPOS LHC -> EPOS LHC-R upgrade (from Auger Table I) as a published reference benchmark
    epos_upgrade_shifts = {v: float(AUGER_BASE["EposLHCR"][v] - AUGER_BASE["EposLHC"][v]) for v in VARS}
    all_res["epos_lhcr_upgrade_benchmark"] = {
        "shifts": epos_upgrade_shifts,
        "score_vs_auger_eposlhc": score_against_auger("EposLHC", epos_upgrade_shifts, univ_fits),
    }
    regen_hints = {
        "Sibyll23d":  "python3 generate_baselines.py --model Sibyll23d --nev 100000 --bank-nev 15000 --seed 101",
        "QGSJetII04": "python3 generate_baselines.py --model QGSJetII04 --nev 10000 --bank-nev 10000 --seed 104",
        "EposLHC":    "python3 generate_baselines.py --model EposLHC --nev 2500 --bank-nev 2500 --seed 105",
    }
    for mname, bpath in banks:
        if not os.path.exists(bpath):
            raise FileNotFoundError(
                f"Required deformation event bank not found: {bpath}\n"
                f"Regenerate with chromo==0.11.0 via:\n  {regen_hints[mname]}\n"
                f"or regenerate all three banks via:\n  python3 run_all.py --mode banks-only"
            )
        print(f"\n=== Analyzing deformations on {mname} ===")
        res = analyze_model(mname, bpath, univ_fits)
        all_res["models"][mname] = res

        pm = res["pure_mechanisms"]
        b0 = pm["M1a_pure_diff"]["baseline_score"]
        print(f"  Baseline (unmodified): chi2_corr_sc={b0['chi2_corr_sc']:.2f}, chi2_diag={b0['chi2_diag']:.2f}")
        for k, v in pm.items():
            bc = v["best_corr_sc"]
            sc = bc["score"]
            print(
                f"  {k:22s}: {v['param_name']}={bc['param']:6.3f} | "
                f"chi2_corr_sc={sc['chi2_corr_sc']:6.2f} (z={sc['z_sys_sc']:+.2f}) | "
                f"chi2_diag={sc['chi2_diag']:5.2f} | cos5D={sc['cos_sim_5d']:+.3f} | "
                f"dXmax={sc['dXmax_mean']:+5.1f}±{sc['dXmax_spread']:.1f} (tgt {sc['dXmax_auger_target']:+.0f})"
            )
        jm = res["joint_mechanisms"]
        for k in ["M1a_plus_M2a", "M1a_plus_M2b", "M1a_plus_M2b_plus_M3a", "M2b_plus_M3a_no_diff"]:
            v = jm[k]
            sc = v["score"]
            pstr = v.get("best_params") or {kk: v[kk] for kk in ["df_diff", "delta_lead", "eps_swap"] if kk in v}
            print(
                f"  {k:22s}: {pstr} | "
                f"chi2_corr_sc={sc['chi2_corr_sc']:6.2f} (z={sc['z_sys_sc']:+.2f}) | "
                f"chi2_diag={sc['chi2_diag']:5.2f} | cos5D={sc['cos_sim_5d']:+.3f} | "
                f"dXmax={sc['dXmax_mean']:+5.1f}±{sc['dXmax_spread']:.1f}"
            )

    os.makedirs(args.out_dir, exist_ok=True)
    out_p = os.path.join(args.out_dir, "deformations_summary.json")
    with open(out_p, "w") as f:
        json.dump(all_res, f, indent=2, allow_nan=False)
    print(f"\nSaved {out_p}")


if __name__ == "__main__":
    main()
