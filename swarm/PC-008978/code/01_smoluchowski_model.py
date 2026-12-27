#!/usr/bin/env python3
"""
Coupled bipolar Smoluchowski coagulation-fragmentation-cancellation kinetic PDE
for quiet-Sun magnetic network elements driven by:
  - Constant convective small-scale dynamo (SSD) bipole emergence S_SSD(Phi),
    optionally suppressed by phenomenological quenching 1 - q * a / (a + b_sat)
  - Real SILSO monthly sunspot number V2.0 (Cycles 23-25, 1996.04-2026.87),
    tested with both 13-month smoothed and raw monthly forcing
  - Exact signed-flux-conserving same-polarity merging (K_merge)
  - Exact partial opposite-polarity cancellation: (Phi_1, -Phi_2) -> |Phi_1 - Phi_2| (K_can)
  - Exact flux-conserving binary fragmentation (nu_f)

Baseline parameters (K0, F_SSD, F_AR, nu_f0) are calibrated to target the quiet-Sun
flux scale, SDO/HMI crossover Phi_c ~ 1.1e19 Mx, and antiphase drop (so the baseline
numerical value of Phi_c is a calibrated fit rather than an independent prediction,
whereas the opposite-phase sign reversal at q=0 is a robust structural feature verified across
factor-of-3 variations in K0 and joint source rates, obeying exact K0*S scaling).

Computes and compares against Jin et al. (2026, ApJS 283, 33) HMI Cycle 24/25
Table 1 monthly flux ranges and Section 5 antiphase drop definitions:
  - d_min = (F_anti,max - F_anti,min) / F_anti,min  (relative to solar minimum)
  - r_Jin = (F_anti,min - F_anti,max) / F_anti,max  (relative to solar maximum, Fig. 10c)
"""
import os
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.sparse import csr_matrix

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(BASE_DIR, "data")


def load_silso(start_yr=1996.0, end_yr=2026.9, smooth_months=13):
    df = pd.read_csv(os.path.join(DATA_DIR, "SN_m_tot_V2.0.csv"), sep=";", header=None,
                     names=["yr", "mo", "dec_yr", "ssn", "std", "n_obs", "prov"])
    df = df[(df["dec_yr"] >= start_yr) & (df["dec_yr"] <= end_yr)].copy()
    df["ssn_s"] = df["ssn"].rolling(smooth_months, center=True, min_periods=3).mean()
    # Normalized solar activity proxy (scaled so Cycle 23/25 smoothed max ~ 1.0)
    scale = 180.0
    df["act"] = np.clip(df["ssn_s"].to_numpy() / scale, 0.0, 2.0)
    df["act_raw"] = np.clip(df["ssn"].to_numpy() / scale, 0.0, 2.0)
    return df.reset_index(drop=True)


class SmoluchowskiQS:
    """
    Symmetric bipolar (n_+ = n_- = n) kinetic population-balance model on log-spaced flux grid.
    Units: Phi in [Mx], time in [days], n_i = number of elements (EACH polarity) in bin i
    over the full quiet-Sun solar photosphere area (4 pi R_sun^2; visible hemisphere = 0.5x).
    Total full-Sun unsigned flux = 2 * sum_i n_i * Phi_i [Mx].
    """
    def __init__(self, n_bins=80, phi_min=1e17, phi_max=1e22,
                 K0=2.5e-6, kernel_p=0.5, can_ratio=1.0,
                 nu_f0=0.45, gamma_f=0.35, phi_f_ref=1e19,
                 tau_diff0=100.0, phi_diff_ref=1e21, diff_p=0.5):
        self.N = n_bins
        self.edges = np.geomspace(phi_min, phi_max, n_bins + 1)
        self.phi = np.sqrt(self.edges[:-1] * self.edges[1:])
        self.dphi = np.diff(self.edges)
        self.dlog = np.log(self.edges[1] / self.edges[0])
        self.K0 = K0
        self.kernel_p = kernel_p
        self.can_ratio = can_ratio
        self.nu_f0 = nu_f0
        self.gamma_f = gamma_f
        self.phi_f_ref = phi_f_ref
        self.tau_diff0 = tau_diff0
        self.phi_diff_ref = phi_diff_ref
        self.diff_p = diff_p

        # Encounter kernel matrix K[i,j] (symmetric, [day^-1 per element])
        ri = (self.phi / 1e19) ** 0.5
        self.K = K0 * ((ri[:, None] + ri[None, :]) / 2.0) ** (2.0 * kernel_p)

        # Exact flux-conserving linear redistribution weights for merging and partial cancellation
        p_sum = self.phi[:, None] + self.phi[None, :]
        self.m_lo, self.m_w = self._interp_weights(p_sum)

        p_diff = np.abs(self.phi[:, None] - self.phi[None, :])
        self.c_lo, self.c_w = self._interp_weights(p_diff)
        self.c_zero = (np.arange(self.N)[:, None] == np.arange(self.N)[None, :])

        # Binary fragmentation: 3-point symmetric split f in {0.25, 0.5, 0.75}
        self.nu_f = nu_f0 * (self.phi / phi_f_ref) ** gamma_f
        self.nu_f[:2] = 0.0
        self.frag_mat = np.zeros((self.N, self.N))
        for i in range(self.N):
            if self.nu_f[i] <= 0:
                continue
            self.frag_mat[i, i] -= self.nu_f[i]
            for f, wf in [(0.25, 0.25), (0.5, 0.5), (0.75, 0.25)]:
                target = f * self.phi[i]
                k_lo, w_hi = self._scalar_weight(target)
                if k_lo < 0:
                    self.frag_mat[0, i] += self.nu_f[i] * (2.0 * wf) * (target / self.phi[0])
                else:
                    w_lo = 1.0 - w_hi
                    flux_chk = w_lo * self.phi[k_lo] + w_hi * self.phi[k_lo + 1]
                    scale = target / flux_chk
                    self.frag_mat[k_lo, i] += self.nu_f[i] * 2.0 * wf * w_lo * scale
                    self.frag_mat[k_lo + 1, i] += self.nu_f[i] * 2.0 * wf * w_hi * scale

        # High-flux sink + 10-yr turnover floor
        self.sink = (1.0 / tau_diff0) * (self.phi / phi_diff_ref) ** diff_p
        self.sink += 1.0 / 3650.0

        self.m_lo_f = self.m_lo.ravel()
        self.m_wh_f = self.m_w.ravel()
        self.m_wl_f = 1.0 - self.m_wh_f
        self.c_lo_f = self.c_lo.ravel()
        self.c_wh_f = self.c_w.ravel()
        self.c_wl_f = 1.0 - self.c_wh_f
        self.p_diff = p_diff
        self.c_below = p_diff < self.phi[0]
        self.c_below_fac = np.where(self.c_below, p_diff / self.phi[0], 0.0)
        self.tril_mask = np.tril(np.ones((self.N, self.N), dtype=np.float64), k=-1)
        self.K_c = self.can_ratio * self.K

        # Exact sparse bilinear gain operator G_sp (N x N^2) and exact sparse Jacobian operator
        # Mathematically identical to bincount RHS to machine precision (~4e-16), ~3.7x faster
        N = self.N
        G = np.zeros((N, N * N), dtype=np.float64)
        idx = np.arange(N * N)
        wm = 0.5 * self.K.ravel()
        G[self.m_lo_f, idx] += wm * self.m_wl_f
        G[self.m_lo_f + 1, idx] += wm * self.m_wh_f
        wc = (self.K_c * self.tril_mask).ravel()
        ab = (~self.c_below).ravel()
        G[self.c_lo_f[ab], idx[ab]] += wc[ab] * self.c_wl_f[ab]
        G[self.c_lo_f[ab] + 1, idx[ab]] += wc[ab] * self.c_wh_f[ab]
        G[0, :] += wc * self.c_below_fac.ravel()
        self.G_sp = csr_matrix(G)
        G3 = G.reshape(N, N, N)
        G3_sym = G3 + np.transpose(G3, (0, 2, 1))
        self.G_jac_sp = csr_matrix(np.transpose(G3_sym, (0, 2, 1)).reshape(N * N, N))
        self.K_tot = self.K + self.K_c
        self.L_mat = self.frag_mat - np.diag(self.sink)
        self._eye = np.eye(N)

    def _scalar_weight(self, x):
        if x <= self.phi[0]:
            return -1, 0.0
        if x >= self.phi[-1]:
            return self.N - 2, 1.0
        lp = np.log(self.phi)
        lx = np.log(x)
        k = int(np.searchsorted(lp, lx, side="right") - 1)
        k = min(max(k, 0), self.N - 2)
        w_hi = (lx - lp[k]) / (lp[k + 1] - lp[k])
        return k, float(w_hi)

    def _interp_weights(self, mat):
        lp = np.log(self.phi)
        lmat = np.log(np.maximum(mat, self.phi[0] * 1e-6))
        lo = np.clip(np.searchsorted(lp, lmat, side="right") - 1, 0, self.N - 2)
        phi_lo = self.phi[lo]
        phi_hi = self.phi[lo + 1]
        w_hi = np.clip((mat - phi_lo) / (phi_hi - phi_lo), 0.0, 1.0)
        return lo, w_hi

    def make_source(self, total_flux_rate_mx_per_day, log10_mu, log10_sig, power_slope=None):
        l10 = np.log10(self.phi)
        if power_slope is None:
            prof = np.exp(-0.5 * ((l10 - log10_mu) / log10_sig) ** 2)
        else:
            prof = np.where((l10 >= log10_mu) & (l10 <= log10_sig), self.phi ** (power_slope + 1.0), 0.0)
        flx = np.sum(prof * self.phi)
        if flx <= 0:
            return np.zeros(self.N)
        return prof * (0.5 * total_flux_rate_mx_per_day / flx)

    def rhs_bincount(self, n, S_ext):
        """Reference bincount RHS (for cross-check against sparse CSR operator)."""
        n = np.maximum(n, 0.0)
        nn = np.outer(n, n)
        Rm_f = (0.5 * self.K * nn).ravel()
        loss_m = n * (self.K @ n)
        gain_m = (np.bincount(self.m_lo_f, weights=Rm_f * self.m_wl_f, minlength=self.N)
                  + np.bincount(self.m_lo_f + 1, weights=Rm_f * self.m_wh_f, minlength=self.N))
        loss_c = n * (self.K_c @ n)
        Rc = self.K_c * nn * self.tril_mask
        r_ab = np.where(~self.c_below, Rc, 0.0).ravel()
        gain_c = (np.bincount(self.c_lo_f, weights=r_ab * self.c_wl_f, minlength=self.N)
                  + np.bincount(self.c_lo_f + 1, weights=r_ab * self.c_wh_f, minlength=self.N))
        gain_c[0] += float(np.sum(Rc * self.c_below_fac))
        return S_ext + (gain_m - loss_m) + (gain_c - loss_c) + (self.frag_mat @ n) - self.sink * n

    def rhs(self, n, S_ext):
        """d n_k / dt for each polarity (symmetric n_+ = n_- = n)."""
        n = np.maximum(n, 0.0)
        nn = (n[:, None] * n[None, :]).ravel()
        return S_ext + self.G_sp.dot(nn) - n * (self.K_tot @ n) + self.L_mat @ n

    def jac(self, n):
        """Exact analytical Jacobian J[k, j] = d(rhs_k) / d(n_j)."""
        n = np.maximum(n, 0.0)
        return (self.G_jac_sp.dot(n).reshape(self.N, self.N)
                - np.diag(self.K_tot @ n) - n[:, None] * self.K_tot + self.L_mat)

    def step_rk4(self, n, S_ext, dt):
        max_rate = float(np.max(self.nu_f + self.sink + (1.0 + self.can_ratio) * (self.K @ n)))
        n_sub = max(1, min(60, int(np.ceil(dt * max_rate / 1.2))))
        h = dt / n_sub
        y = n
        for _ in range(n_sub):
            k1 = self.rhs(y, S_ext)
            k2 = self.rhs(y + 0.5 * h * k1, S_ext)
            k3 = self.rhs(y + 0.5 * h * k2, S_ext)
            k4 = self.rhs(y + h * k3, S_ext)
            y = np.maximum(y + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), 0.0)
        return y

    def check_conservation(self, n):
        nn = np.outer(n, n)
        R_m = 0.5 * self.K * nn
        loss_m = n * (self.K @ n)
        gain_m = np.zeros(self.N)
        np.add.at(gain_m, self.m_lo, R_m * (1.0 - self.m_w))
        np.add.at(gain_m, self.m_lo + 1, R_m * self.m_w)
        err_merge = abs(np.sum((gain_m - loss_m) * self.phi)) / max(np.sum(loss_m * self.phi), 1e-30)

        df = self.frag_mat @ n
        err_frag = abs(np.sum(df * self.phi)) / max(np.sum(self.nu_f * n * self.phi), 1e-30)

        K_c = self.can_ratio * self.K
        loss_c = n * (K_c @ n)
        R_c_pos = np.tril(K_c * nn, k=-1)
        p_diff = np.abs(self.phi[:, None] - self.phi[None, :])
        below = p_diff < self.phi[0]
        gain_c = np.zeros(self.N)
        np.add.at(gain_c, self.c_lo, np.where(~below, R_c_pos, 0.0) * (1.0 - self.c_w))
        np.add.at(gain_c, self.c_lo + 1, np.where(~below, R_c_pos, 0.0) * self.c_w)
        gain_c[0] += np.sum(np.where(below, R_c_pos * (p_diff / self.phi[0]), 0.0))
        actual_loss = np.sum((loss_c - gain_c) * self.phi)
        exact_loss = np.sum(K_c * nn * np.minimum(self.phi[:, None], self.phi[None, :]))
        err_can = abs(actual_loss - exact_loss) / max(exact_loss, 1e-30)
        return err_merge, err_frag, err_can


def fit_smooth_dpl(phi, n_bin, dlog, phi_lo=3e17, phi_hi=1e21):
    ok = (phi >= phi_lo) & (phi <= phi_hi) & (n_bin > 0)
    x = phi[ok]
    p = n_bin[ok] / (x * dlog)
    p = p / np.trapezoid(p, x)
    lx = np.log(x)
    ly = np.log(np.maximum(p, 1e-60))

    def obj(th):
        a, b, lxc, ls = th
        s = np.exp(ls)
        u = np.clip(s * (lx - lxc), -60.0, 60.0)
        lpred = a * (lx - lxc) + ((b - a) / s) * np.logaddexp(0.0, u)
        c = np.mean(ly - lpred)
        return float(np.mean((ly - (lpred + c)) ** 2))

    p0 = [-1.75, -2.5, np.log(2e19), np.log(2.5)]
    bnds = [(-3.5, -0.5), (-5.5, -1.0), (np.log(1e18), np.log(3e20)), (np.log(0.5), np.log(10.0))]
    res = minimize(obj, p0, method="L-BFGS-B", bounds=bnds)
    a, b, lxc, ls = res.x
    return {"alpha": float(a), "beta": float(b), "xc_Mx": float(np.exp(lxc)),
            "sigma": float(np.exp(ls)), "rmse_log": float(np.sqrt(res.fun))}


def run_cycle(model, S_ssd, S_ar_unit, acts, dt_days=2.0, q_quench=0.0, b_sat=0.8, spinup_days=600.0):
    """Explicit CFL-substepped RK4 integration across SILSO activity sequence."""
    n = np.zeros(model.N)
    n_spin = int(round(spinup_days / dt_days))
    a0 = float(acts[0])
    S0 = S_ssd * (1.0 - q_quench * (a0 / (a0 + b_sat))) + a0 * S_ar_unit
    for _ in range(n_spin):
        n = model.step_rk4(n, S0, dt_days)
    steps_per_mo = max(1, int(round(30.4375 / dt_days)))
    dt = 30.4375 / steps_per_mo
    snaps = np.zeros((len(acts), model.N))
    for m, a in enumerate(acts):
        a = float(a)
        S_m = S_ssd * (1.0 - q_quench * (a / (a + b_sat))) + a * S_ar_unit
        for _ in range(steps_per_mo):
            n = model.step_rk4(n, S_m, dt)
        snaps[m] = n
    return snaps


def run_cycle_cn(model, S_ssd, S_ar_unit, acts, q_quench=0.0, b_sat=0.8, nsub=8):
    """
    Implicit Crank-Nicolson (exact sparse analytical Jacobian) integration initialized
    from damped-Newton steady state at acts[0]. Matches RK4 to <1e-6 on smoothed SILSO
    and ~1e-4 on raw monthly SILSO while running ~18x faster.
    """
    a0 = float(acts[0])
    S0 = S_ssd * (1.0 - q_quench * (a0 / (a0 + b_sat))) + a0 * S_ar_unit
    n = np.maximum(S0, 1e-10)
    sn_norm = max(1.0, float(np.linalg.norm(S0)))
    for _ in range(40):
        f = model.rhs(n, S0)
        fn0 = float(np.linalg.norm(f))
        if fn0 < 1e-12 * sn_norm:
            break
        dn = np.linalg.solve(model.jac(n), -f)
        al = 1.0
        while al > 1e-4:
            nt = np.maximum(n + al * dn, 0.0)
            if float(np.linalg.norm(model.rhs(nt, S0))) < fn0:
                n = nt
                break
            al *= 0.5
        else:
            n = np.maximum(n + al * dn, 0.0)

    h = 30.4375 / nsub
    snaps = np.zeros((len(acts), model.N))
    for i, a in enumerate(acts):
        a = float(a)
        Sm = S_ssd * (1.0 - q_quench * (a / (a + b_sat))) + a * S_ar_unit
        for _ in range(nsub):
            fn = model.rhs(n, Sm)
            y = n.copy()
            for _ in range(6):
                fy = model.rhs(y, Sm)
                res = y - n - 0.5 * h * (fy + fn)
                if float(np.linalg.norm(res)) < 1e-11 * max(1.0, float(np.linalg.norm(y))):
                    break
                dy = np.linalg.solve(model._eye - 0.5 * h * model.jac(y), -res)
                y = np.maximum(y + dy, 0.0)
            n = y
        snaps[i] = n
    return snaps


def summarize_run(model, snaps, acts, tag=""):
    """Compute per-bin correlation r(Phi), Phi_c, both antiphase-drop metrics (d_min & r_Jin), total flux, DPL."""
    flux_bin = 2.0 * snaps * model.phi[None, :]
    tot_flux = np.sum(flux_bin, axis=1)
    ac = acts - np.mean(acts)
    ac_sd = np.std(ac)
    fc = flux_bin - np.mean(flux_bin, axis=0, keepdims=True)
    f_sd = np.std(fc, axis=0)
    corr = np.where(f_sd > 1e-30, np.mean(fc * ac[:, None], axis=0) / (f_sd * ac_sd), 0.0)

    m_min = acts <= np.quantile(acts, 0.15)
    m_max = acts >= np.quantile(acts, 0.85)
    f_min = np.mean(flux_bin[m_min], axis=0)
    f_max = np.mean(flux_bin[m_max], axis=0)
    rel_chg = (f_max - f_min) / np.maximum(f_min, 1e-30)

    phi_c = np.nan
    idx_search = np.flatnonzero(model.phi >= 5e17)
    for k in range(len(idx_search) - 1):
        i0, i1 = idx_search[k], idx_search[k + 1]
        if corr[i0] < 0 and corr[i1] >= 0:
            w = -corr[i0] / (corr[i1] - corr[i0])
            phi_c = float(np.exp(np.log(model.phi[i0]) * (1 - w) + np.log(model.phi[i1]) * w))
            break

    anti_bins = (corr < -0.1) & (model.phi >= 1e17) & (model.phi <= 1e21)
    inph_bins = (corr > 0.1) & (model.phi >= 1e17) & (model.phi <= 1e21)
    anti_min_v = float(np.mean(np.sum(flux_bin[m_min][:, anti_bins], axis=1))) if np.any(anti_bins) else 0.0
    anti_max_v = float(np.mean(np.sum(flux_bin[m_max][:, anti_bins], axis=1))) if np.any(anti_bins) else 0.0
    inph_min_v = float(np.mean(np.sum(flux_bin[m_min][:, inph_bins], axis=1))) if np.any(inph_bins) else 0.0
    inph_max_v = float(np.mean(np.sum(flux_bin[m_max][:, inph_bins], axis=1))) if np.any(inph_bins) else 0.0

    # d_min = (max - min)/min; r_Jin = (min - max)/max (Jin et al. 2026 Sec. 5 / Fig. 10c)
    anti_dmin = (anti_max_v - anti_min_v) / max(anti_min_v, 1e-30) if np.any(anti_bins) else 0.0
    anti_rjin = (anti_min_v - anti_max_v) / max(anti_max_v, 1e-30) if np.any(anti_bins) else 0.0
    inph_rise = (inph_max_v - inph_min_v) / max(inph_min_v, 1e-30) if np.any(inph_bins) else 0.0
    inph_varfrac = (inph_max_v - inph_min_v) / max(inph_max_v, 1e-30) if np.any(inph_bins) else 0.0

    tot_min = float(np.mean(tot_flux[m_min]))
    tot_max = float(np.mean(tot_flux[m_max]))

    n_min = np.mean(snaps[m_min], axis=0)
    n_max = np.mean(snaps[m_max], axis=0)
    dpl_min = fit_smooth_dpl(model.phi, n_min, model.dlog, phi_lo=5e17, phi_hi=1e21)
    dpl_max = fit_smooth_dpl(model.phi, n_max, model.dlog, phi_lo=5e17, phi_hi=1e21)
    return {
        "tag": tag,
        "tot_flux_min_1e23": tot_min / 1e23,
        "tot_flux_max_1e23": tot_max / 1e23,
        "tot_ratio": tot_max / max(tot_min, 1e-30),
        "phi_c_Mx": phi_c,
        "anti_flux_frac_min": anti_min_v / max(tot_min, 1e-30),
        "anti_flux_frac_max": anti_max_v / max(tot_max, 1e-30),
        "anti_chg_pct": 100.0 * anti_dmin,
        "anti_r_jin_pct": 100.0 * anti_rjin,
        "inph_chg_pct": 100.0 * inph_rise,
        "inph_var_frac_pct": 100.0 * inph_varfrac,
        "min_corr": float(np.min(corr[(model.phi >= 1e18) & (model.phi <= 1e21)])),
        "max_corr": float(np.max(corr[(model.phi >= 1e18) & (model.phi <= 1e21)])),
        "alpha_min": dpl_min["alpha"], "beta_min": dpl_min["beta"], "xc_min_Mx": dpl_min["xc_Mx"],
        "alpha_max": dpl_max["alpha"], "beta_max": dpl_max["beta"], "xc_max_Mx": dpl_max["xc_Mx"],
        "corr": corr, "rel_chg": rel_chg, "tot_flux": tot_flux, "flux_bin": flux_bin,
        "n_min": n_min, "n_max": n_max,
    }


def window_metrics(model, snaps, acts, mask, anti_bins_ref=None):
    """Evaluate both extreme-month (Jin+2026 Table 1 / Sec. 5) and 15%-quantile metrics on a time window."""
    flux_bin = 2.0 * snaps * model.phi[None, :]
    fb = flux_bin[mask]
    tf = np.sum(fb, axis=1)
    ac = acts[mask]
    ac0 = ac - ac.mean()
    fc0 = fb - fb.mean(axis=0, keepdims=True)
    sd_f = np.std(fc0, axis=0)
    corr = np.where(sd_f > 1e-30, np.mean(fc0 * ac0[:, None], axis=0) / (sd_f * np.std(ac0)), 0.0)

    phi_c = np.nan
    idx = np.flatnonzero(model.phi >= 5e17)
    for k in range(len(idx) - 1):
        i0, i1 = idx[k], idx[k + 1]
        if corr[i0] < 0 and corr[i1] >= 0:
            w = -corr[i0] / (corr[i1] - corr[i0])
            phi_c = float(np.exp(np.log(model.phi[i0]) * (1 - w) + np.log(model.phi[i1]) * w))
            break

    if anti_bins_ref is None:
        anti_b = (corr < -0.1) & (model.phi >= 1e17) & (model.phi <= 1e21)
        inph_b = (corr > 0.1) & (model.phi >= 1e17) & (model.phi <= 1e21)
    else:
        anti_b, inph_b = anti_bins_ref
    f_anti = np.sum(fb[:, anti_b], axis=1)
    f_inph = np.sum(fb[:, inph_b], axis=1)

    t_min_e, t_max_e = float(tf.min()), float(tf.max())
    a_hi_e, a_lo_e = float(f_anti.max()), float(f_anti.min())
    i_lo_e, i_hi_e = float(f_inph.min()), float(f_inph.max())

    qm = ac <= np.quantile(ac, 0.15)
    qx = ac >= np.quantile(ac, 0.85)
    t_min_q, t_max_q = float(tf[qm].mean()), float(tf[qx].mean())
    a_min_q, a_max_q = float(f_anti[qm].mean()), float(f_anti[qx].mean())
    i_min_q, i_max_q = float(f_inph[qm].mean()), float(f_inph[qx].mean())

    return {
        "phi_c": phi_c, "bins": (anti_b, inph_b),
        "a_max_ext": float(ac.max()), "a_max_q15": float(ac[qx].mean()),
        # Visible-hemisphere = 0.5 * full-Sun (in 10^22 Mx, directly matching Jin+2026 Table 1)
        "tot_ext_min_vis_1e22": 0.5 * t_min_e / 1e22,
        "tot_ext_max_vis_1e22": 0.5 * t_max_e / 1e22,
        "tot_ext_rat": t_max_e / max(t_min_e, 1e-30),
        "tot_ext_varfrac_pct": (t_max_e - t_min_e) / max(t_max_e, 1e-30) * 100.0,
        "tot_q_min_1e23": t_min_q / 1e23,
        "tot_q_max_1e23": t_max_q / 1e23,
        "tot_q_rat": t_max_q / max(t_min_q, 1e-30),
        "anti_ext_hi_vis_1e22": 0.5 * a_hi_e / 1e22,
        "anti_ext_lo_vis_1e22": 0.5 * a_lo_e / 1e22,
        "anti_ext_dmin_pct": (a_lo_e - a_hi_e) / max(a_hi_e, 1e-30) * 100.0,
        "anti_ext_rjin_pct": (a_hi_e - a_lo_e) / max(a_lo_e, 1e-30) * 100.0,
        "anti_q_dmin_pct": (a_max_q - a_min_q) / max(a_min_q, 1e-30) * 100.0,
        "anti_q_rjin_pct": (a_min_q - a_max_q) / max(a_max_q, 1e-30) * 100.0,
        "anti_frac_min_ext_pct": a_hi_e / max(t_min_e, 1e-30) * 100.0,
        "anti_frac_max_ext_pct": a_lo_e / max(t_max_e, 1e-30) * 100.0,
        "anti_frac_min_q_pct": a_min_q / max(t_min_q, 1e-30) * 100.0,
        "anti_frac_max_q_pct": a_max_q / max(t_max_q, 1e-30) * 100.0,
        "inph_ext_varfrac_pct": (i_hi_e - i_lo_e) / max(i_hi_e, 1e-30) * 100.0,
        "inph_q_chg_pct": (i_max_q - i_min_q) / max(i_min_q, 1e-30) * 100.0,
    }


def main():
    t0 = time.time()
    silso = load_silso(1996.0, 2026.9, smooth_months=13)
    acts_s = silso["act"].to_numpy()
    acts_m = silso["act_raw"].to_numpy()
    m_full = np.ones(len(silso), dtype=bool)
    m_hmi = (((silso["yr"] > 2010) | ((silso["yr"] == 2010) & (silso["mo"] >= 4))) &
             ((silso["yr"] < 2025) | ((silso["yr"] == 2025) & (silso["mo"] <= 6)))).to_numpy()
    m_c24 = (((silso["yr"] > 2010) | ((silso["yr"] == 2010) & (silso["mo"] >= 4))) &
             ((silso["yr"] < 2019) | ((silso["yr"] == 2019) & (silso["mo"] <= 12)))).to_numpy()
    m_c25 = (((silso["yr"] > 2019) | ((silso["yr"] == 2019) & (silso["mo"] >= 12))) &
             ((silso["yr"] < 2025) | ((silso["yr"] == 2025) & (silso["mo"] <= 6)))).to_numpy()
    print(f"SILSO loaded: {len(silso)} mo ({silso['dec_yr'].iloc[0]:.2f}..{silso['dec_yr'].iloc[-1]:.2f}), "
          f"HMI={m_hmi.sum()} mo (C24={m_c24.sum()}, C25={m_c25.sum()})")

    # Baseline parameters calibrated to target quiet-Sun flux scale, HMI crossover ~1.1e19 Mx,
    # and antiphase drop (so baseline Phi_c is a calibration fit, not an independent prediction; see K0/S scaling below).
    base_kw = dict(n_bins=80, phi_min=1e17, phi_max=1e22,
                   K0=1.2e-4, kernel_p=0.5, can_ratio=1.0,
                   nu_f0=0.40, gamma_f=0.35, phi_f_ref=1e19,
                   tau_diff0=35.0, phi_diff_ref=1.5e21, diff_p=0.5)
    m = SmoluchowskiQS(**base_kw)

    # 1. Exact conservation & sparse-operator equivalence checks
    n_test = np.exp(-0.5 * ((np.log10(m.phi) - 18.8) / 0.6) ** 2) * 1e3
    n_test[:3] = 0.0
    n_test[-8:] = 0.0
    em, ef, ec = m.check_conservation(n_test)
    F_ssd = 4.0e22
    F_ar = 3.5e22
    S_ssd = m.make_source(F_ssd, 17.8, 0.35)
    S_ar = m.make_source(F_ar, 20.1, 0.45)
    r_sp = m.rhs(n_test, S_ssd)
    r_bc = m.rhs_bincount(n_test, S_ssd)
    sp_err = float(np.linalg.norm(r_sp - r_bc) / np.linalg.norm(r_bc))
    print(f"[INVARIANTS] merge_err={em:.2e}, frag_err={ef:.2e}, cancel_exact_err={ec:.2e}, sparse_rhs_err={sp_err:.2e}", flush=True)
    assert em < 1e-12 and ef < 1e-12 and ec < 1e-12 and sp_err < 1e-14

    # 2. Baseline q-sweep (exact RK4 on 371-mo 13-mo smoothed SILSO, F_AR/F_SSD = 0.875)
    print("\n[BASELINE RK4 Q-SWEEP] (13-mo smoothed SILSO, 371 mo, F_AR/F_SSD=0.875):")
    q_rows = []
    saved_runs = {}
    for qv in [0.0, 0.15, 0.25, 0.30, 0.50, 0.75]:
        snaps = run_cycle(m, S_ssd, S_ar, acts_s, dt_days=5.0, q_quench=qv, b_sat=0.8)
        s = summarize_run(m, snaps, acts_s, tag=f"q={qv:.2f}")
        saved_runs[qv] = s
        row = {k: v for k, v in s.items() if np.isscalar(v) or isinstance(v, (str, float, int))}
        q_rows.append(row)
        print(f"  q={qv:.2f}: F_QS=[{s['tot_flux_min_1e23']:.2f}, {s['tot_flux_max_1e23']:.2f}]e23 ({s['tot_ratio']:.2f}x) | "
              f"Phi_c={s['phi_c_Mx']:.2e} | d_min={s['anti_chg_pct']:+6.2f}% r_Jin={s['anti_r_jin_pct']:5.2f}% | "
              f"f_anti=[{s['anti_flux_frac_min']*100:.1f}%->{s['anti_flux_frac_max']*100:.1f}%] | inph={s['inph_chg_pct']:+6.1f}%", flush=True)
    pd.DataFrame(q_rows).to_csv(os.path.join(DATA_DIR, "smoluchowski_q_sweep.csv"), index=False)

    # Cross-check CN8 vs RK4 on baseline q=0 (smoothed)
    sn_cn0 = run_cycle_cn(m, S_ssd, S_ar, acts_s, q_quench=0.0, b_sat=0.8, nsub=8)
    s_cn0 = summarize_run(m, sn_cn0, acts_s, tag="cn8_check")
    cn_diff = abs(s_cn0["anti_chg_pct"] - saved_runs[0.0]["anti_chg_pct"]) / abs(saved_runs[0.0]["anti_chg_pct"])
    print(f"[CN8 vs RK4 CHECK] smoothed q=0 anti_chg rel_diff={cn_diff:.2e}, Phi_c rel_diff="
          f"{abs(s_cn0['phi_c_Mx'] - saved_runs[0.0]['phi_c_Mx'])/saved_runs[0.0]['phi_c_Mx']:.2e}", flush=True)
    assert cn_diff < 1e-5

    # Also compute K0/3 and 3*K0 profiles (q=0, 371-mo smoothed) and raw monthly baseline for plotting
    m_klo = SmoluchowskiQS(**{**base_kw, "K0": base_kw["K0"] / 3.0})
    sn_klo = run_cycle_cn(m_klo, m_klo.make_source(F_ssd, 17.8, 0.35), m_klo.make_source(F_ar, 20.1, 0.45), acts_s, q_quench=0.0)
    s_klo = summarize_run(m_klo, sn_klo, acts_s, tag="K0/3")
    m_khi = SmoluchowskiQS(**{**base_kw, "K0": base_kw["K0"] * 3.0})
    sn_khi = run_cycle_cn(m_khi, m_khi.make_source(F_ssd, 17.8, 0.35), m_khi.make_source(F_ar, 20.1, 0.45), acts_s, q_quench=0.0)
    s_khi = summarize_run(m_khi, sn_khi, acts_s, tag="3*K0")

    sn_raw_q0 = run_cycle_cn(m, S_ssd, S_ar, acts_m, q_quench=0.0, b_sat=0.8, nsub=8)
    s_raw_q0 = summarize_run(m, sn_raw_q0, acts_m, tag="raw_q0")

    np.savez_compressed(
        os.path.join(DATA_DIR, "smoluchowski_profiles.npz"),
        phi=m.phi, dlog=m.dlog, dec_yr=silso["dec_yr"].to_numpy(), acts=acts_s, acts_raw=acts_m,
        tot_flux_q0=saved_runs[0.0]["tot_flux"], corr_q0=saved_runs[0.0]["corr"],
        rel_chg_q0=saved_runs[0.0]["rel_chg"], n_min_q0=saved_runs[0.0]["n_min"], n_max_q0=saved_runs[0.0]["n_max"],
        tot_flux_q3=saved_runs[0.3]["tot_flux"], corr_q3=saved_runs[0.3]["corr"],
        rel_chg_q3=saved_runs[0.3]["rel_chg"], n_min_q3=saved_runs[0.3]["n_min"], n_max_q3=saved_runs[0.3]["n_max"],
        tot_flux_raw_q0=s_raw_q0["tot_flux"],
        corr_klo=s_klo["corr"], phi_c_klo=s_klo["phi_c_Mx"],
        corr_khi=s_khi["corr"], phi_c_khi=s_khi["phi_c_Mx"],
    )

    # 3. Full 371-month 2D attribution grid for BOTH 13-mo smoothed AND raw monthly SILSO
    print("\n[2D ATTRIBUTION GRIDS] (full 371 mo, smoothed_13mo & raw_monthly, CN8):", flush=True)
    far_vals = [0.4, 0.6, 0.8, 0.875, 1.0, 1.2, 1.5, 1.8, 2.5]
    q_vals = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8]
    hmi_rows = []
    grid_legacy_rows = []
    for forcing_name, acts_u in [("smoothed_13mo", acts_s), ("raw_monthly", acts_m)]:
        for far in far_vals:
            S_ar_g = m.make_source(F_ssd * far, 20.1, 0.45)
            for qv in q_vals:
                sn = run_cycle_cn(m, S_ssd, S_ar_g, acts_u, q_quench=qv, b_sat=0.8, nsub=8)
                sf = window_metrics(m, sn, acts_u, m_full)
                sh = window_metrics(m, sn, acts_u, m_hmi)
                s24 = window_metrics(m, sn, acts_u, m_c24, anti_bins_ref=sh["bins"])
                s25 = window_metrics(m, sn, acts_u, m_c25, anti_bins_ref=sh["bins"])
                hmi_rows.append({
                    "forcing": forcing_name, "q": qv, "far_ratio": far,
                    "phi_c_full_Mx": sf["phi_c"], "phi_c_hmi_Mx": sh["phi_c"],
                    "full_q_min_1e23": sf["tot_q_min_1e23"], "full_q_max_1e23": sf["tot_q_max_1e23"],
                    "full_q_rat": sf["tot_q_rat"], "full_q_dmin_pct": sf["anti_q_dmin_pct"],
                    "full_q_rjin_pct": sf["anti_q_rjin_pct"], "full_inph_q_chg_pct": sf["inph_q_chg_pct"],
                    "hmi_q_rat": sh["tot_q_rat"], "hmi_q_dmin_pct": sh["anti_q_dmin_pct"],
                    "hmi_q_rjin_pct": sh["anti_q_rjin_pct"],
                    "c24_ext_min_vis_1e22": s24["tot_ext_min_vis_1e22"],
                    "c24_ext_max_vis_1e22": s24["tot_ext_max_vis_1e22"],
                    "c24_ext_rat": s24["tot_ext_rat"], "c24_ext_varfrac_pct": s24["tot_ext_varfrac_pct"],
                    "c24_ext_dmin_pct": s24["anti_ext_dmin_pct"], "c24_ext_rjin_pct": s24["anti_ext_rjin_pct"],
                    "c24_q_rat": s24["tot_q_rat"], "c24_q_dmin_pct": s24["anti_q_dmin_pct"],
                    "c24_q_rjin_pct": s24["anti_q_rjin_pct"], "c24_inph_varfrac_pct": s24["inph_ext_varfrac_pct"],
                    "c25_ext_min_vis_1e22": s25["tot_ext_min_vis_1e22"],
                    "c25_ext_max_vis_1e22": s25["tot_ext_max_vis_1e22"],
                    "c25_ext_rat": s25["tot_ext_rat"], "c25_ext_varfrac_pct": s25["tot_ext_varfrac_pct"],
                    "c25_ext_dmin_pct": s25["anti_ext_dmin_pct"], "c25_ext_rjin_pct": s25["anti_ext_rjin_pct"],
                    "c25_q_rat": s25["tot_q_rat"], "c25_q_dmin_pct": s25["anti_q_dmin_pct"],
                    "c25_q_rjin_pct": s25["anti_q_rjin_pct"], "c25_inph_varfrac_pct": s25["inph_ext_varfrac_pct"],
                    "c25_fanti_min_ext_pct": s25["anti_frac_min_ext_pct"],
                    "c25_fanti_max_ext_pct": s25["anti_frac_max_ext_pct"],
                    "a_max_c24": s24["a_max_ext"], "a_max_c25": s25["a_max_ext"],
                    "a_max_full_q15": sf["a_max_q15"],
                })
                if forcing_name == "smoothed_13mo":
                    grid_legacy_rows.append({
                        "q": qv, "far_ratio": far, "phi_c_Mx": sf["phi_c"],
                        "anti_chg_pct": sf["anti_q_dmin_pct"], "anti_r_jin_pct": sf["anti_q_rjin_pct"],
                        "inph_chg_pct": sf["inph_q_chg_pct"],
                        "tot_min_1e23": sf["tot_q_min_1e23"], "tot_max_1e23": sf["tot_q_max_1e23"],
                        "tot_ratio": sf["tot_q_rat"],
                        "c24_ext_rat": s24["tot_ext_rat"], "c25_ext_rat": s25["tot_ext_rat"],
                        "c24_ext_dmin_pct": s24["anti_ext_dmin_pct"], "c24_ext_rjin_pct": s24["anti_ext_rjin_pct"],
                        "c25_ext_dmin_pct": s25["anti_ext_dmin_pct"], "c25_ext_rjin_pct": s25["anti_ext_rjin_pct"],
                    })
    hdf = pd.DataFrame(hmi_rows)
    hdf.to_csv(os.path.join(DATA_DIR, "smoluchowski_hmi_comparison.csv"), index=False)
    pd.DataFrame(grid_legacy_rows).to_csv(os.path.join(DATA_DIR, "smoluchowski_2d_grid.csv"), index=False)

    # Compute exact attribution summary table (q_req, q_eff, matched flux ratio, surface/quenching split)
    def interp_q(sub, ycol, target):
        y = sub[ycol].to_numpy()
        x = sub["q"].to_numpy()
        if target <= y[0]:
            return 0.0
        if target > y[-1]:
            return np.nan
        return float(np.interp(target, y, x))

    attr_rows = []
    # Jin et al. (2026) Sec. 5 targets:
    #   C24: -0.7/3.4 => d_min=-20.588%, r_Jin=25.926% (Table 1 monthly ratio 2.40x)
    #   C25: -0.8/3.4 => d_min=-23.529%, r_Jin=30.769% (Table 1 monthly ratio 2.91x)
    #   Exact r_Jin=30.0% => d_min=-23.077%
    targets = [
        ("Full_q15_rJin30", "full_q_rjin_pct", "full_q_dmin_pct", "full_q_rat", "a_max_full_q15", 30.0, 30.0 / 1.3),
        ("C24_ext_Jin26",   "c24_ext_rjin_pct", "c24_ext_dmin_pct", "c24_ext_rat", "a_max_c24", 0.7 / 2.7 * 100.0, 0.7 / 3.4 * 100.0),
        ("C25_ext_Jin26",   "c25_ext_rjin_pct", "c25_ext_dmin_pct", "c25_ext_rat", "a_max_c25", 0.8 / 2.6 * 100.0, 0.8 / 3.4 * 100.0),
        ("C25_q15_rJin30",  "c25_q_rjin_pct",   "c25_q_dmin_pct",   "c25_q_rat",   "a_max_c25", 30.0, 30.0 / 1.3),
    ]
    for forcing_name in ["smoothed_13mo", "raw_monthly"]:
        for far in far_vals:
            sub = hdf[(hdf["forcing"] == forcing_name) & (hdf["far_ratio"] == far)].sort_values("q")
            r0 = sub[sub["q"] == 0.0].iloc[0]
            for tname, rcol, dcol, ratcol, acol, r_targ, d_targ in targets:
                qr = interp_q(sub, rcol, r_targ)
                rat_at_q = float(np.interp(qr, sub["q"], sub[ratcol])) if np.isfinite(qr) else np.nan
                a_ref = float(r0[acol])
                q_eff = qr * a_ref / (a_ref + 0.8) if np.isfinite(qr) else np.nan
                d0 = abs(float(r0[dcol]))
                rj0 = float(r0[rcol])
                surf_d_pct = min(100.0, d0 / d_targ * 100.0) if qr == 0.0 else (d0 / d_targ * 100.0)
                surf_r_pct = min(100.0, rj0 / r_targ * 100.0) if qr == 0.0 else (rj0 / r_targ * 100.0)
                attr_rows.append({
                    "forcing": forcing_name, "target": tname, "far_ratio": far,
                    "d_min_q0_pct": -d0, "r_jin_q0_pct": rj0,
                    "d_min_target_pct": -d_targ, "r_jin_target_pct": r_targ,
                    "q_req": qr, "q_eff_max_pct": 100.0 * q_eff if np.isfinite(q_eff) else np.nan,
                    "tot_rat_q0": float(r0[ratcol]), "tot_rat_at_qreq": rat_at_q,
                    "surf_share_dmin_pct": surf_d_pct, "quench_share_dmin_pct": 100.0 - surf_d_pct,
                    "surf_share_rjin_pct": surf_r_pct, "quench_share_rjin_pct": 100.0 - surf_r_pct,
                })
    adf = pd.DataFrame(attr_rows)
    adf.to_csv(os.path.join(DATA_DIR, "smoluchowski_attribution_summary.csv"), index=False)
    print("\n[ATTRIBUTION SUMMARY — Selected HMI-Relevant Targets]:")
    for fn in ["smoothed_13mo", "raw_monthly"]:
        print(f"  Forcing: {fn}")
        for tname in ["Full_q15_rJin30", "C24_ext_Jin26", "C25_ext_Jin26"]:
            sub = adf[(adf["forcing"] == fn) & (adf["target"] == tname)]
            line = f"    {tname:16s}:"
            for far in [0.4, 0.8, 0.875, 1.2, 1.8]:
                r = sub[sub["far_ratio"] == far].iloc[0]
                line += f" far={far}:q={r['q_req']:.3f}({r['tot_rat_at_qreq']:.2f}x,surf={r['surf_share_dmin_pct']:.0f}%)"
            print(line)

    # 4. Pure q=0 sensitivity sweep (exact RK4 on 3-mo cadence, including K0 & joint-source factor-of-3 checks!)
    acts_g = acts_s[::3]
    print("\n[SENSITIVITY] Pure q=0 mechanism + K0 & joint source scaling (RK4, 3-mo cadence):", flush=True)
    sens_rows = []
    for tag, kw_mod, mu_ssd, mu_ar, f_ssd, f_ar in [
        ("base_q0",          dict(),                           17.8, 20.1, 4.0e22,     3.5e22),
        ("K0/3",             dict(K0=base_kw["K0"] / 3.0),     17.8, 20.1, 4.0e22,     3.5e22),
        ("3*K0",             dict(K0=base_kw["K0"] * 3.0),     17.8, 20.1, 4.0e22,     3.5e22),
        ("S/3",              dict(),                           17.8, 20.1, 4.0e22/3.0, 3.5e22/3.0),
        ("3*S",              dict(),                           17.8, 20.1, 4.0e22*3.0, 3.5e22*3.0),
        ("3*K0_and_S/3",     dict(K0=base_kw["K0"] * 3.0),     17.8, 20.1, 4.0e22/3.0, 3.5e22/3.0),
        ("can_ratio=0.0",    dict(can_ratio=0.0),              17.8, 20.1, 4.0e22,     3.5e22),
        ("can_ratio=0.3",    dict(can_ratio=0.3),              17.8, 20.1, 4.0e22,     3.5e22),
        ("can_ratio=2.0",    dict(can_ratio=2.0),              17.8, 20.1, 4.0e22,     3.5e22),
        ("kernel_p=0.0",     dict(kernel_p=0.0),               17.8, 20.1, 4.0e22,     3.5e22),
        ("kernel_p=1.0",     dict(kernel_p=1.0),               17.8, 20.1, 4.0e22,     3.5e22),
        ("nu_f0=0.15",       dict(nu_f0=0.15),                 17.8, 20.1, 4.0e22,     3.5e22),
        ("nu_f0=0.80",       dict(nu_f0=0.80),                 17.8, 20.1, 4.0e22,     3.5e22),
        ("gamma_f=0.10",     dict(gamma_f=0.10),               17.8, 20.1, 4.0e22,     3.5e22),
        ("gamma_f=0.60",     dict(gamma_f=0.60),               17.8, 20.1, 4.0e22,     3.5e22),
        ("mu_ar=19.6",       dict(),                           17.8, 19.6, 4.0e22,     3.5e22),
        ("mu_ar=20.6",       dict(),                           17.8, 20.6, 4.0e22,     3.5e22),
    ]:
        kw = dict(base_kw)
        kw.update(kw_mod)
        ms = SmoluchowskiQS(**kw)
        sn = run_cycle(ms, ms.make_source(f_ssd, mu_ssd, 0.35), ms.make_source(f_ar, mu_ar, 0.45),
                       acts_g, dt_days=10.0, q_quench=0.0, spinup_days=300.0)
        s = summarize_run(ms, sn, acts_g, tag=tag)
        sens_rows.append({k: v for k, v in s.items() if np.isscalar(v) or isinstance(v, (str, float, int))})
        print(f"  {tag:16s}: Phi_c={s['phi_c_Mx']:.3e} d_min={s['anti_chg_pct']:+6.2f}% r_Jin={s['anti_r_jin_pct']:5.2f}% "
              f"min_r={s['min_corr']:+.3f} max_r={s['max_corr']:+.3f} F_min={s['tot_flux_min_1e23']:.3f}e23 ({s['tot_ratio']:.2f}x)", flush=True)
    pd.DataFrame(sens_rows).to_csv(os.path.join(DATA_DIR, "smoluchowski_sensitivity_q0.csv"), index=False)

    # 5. PDE grid & timestep convergence (exact RK4, q=0 baseline)
    print("\n[CONVERGENCE] PDE grid & timestep convergence (q=0 baseline, RK4):", flush=True)
    conv_rows = []
    for nb, dt_d in [(40, 5.0), (80, 5.0), (160, 5.0), (80, 10.0), (80, 1.0)]:
        kw = dict(base_kw)
        kw["n_bins"] = nb
        mc = SmoluchowskiQS(**kw)
        sn = run_cycle(mc, mc.make_source(F_ssd, 17.8, 0.35), mc.make_source(F_ar, 20.1, 0.45),
                       acts_g, dt_days=dt_d, q_quench=0.0, spinup_days=300.0)
        s = summarize_run(mc, sn, acts_g, tag=f"N{nb}_dt{dt_d}")
        conv_rows.append({
            "n_bins": nb, "dt_days": dt_d, "phi_c_Mx": s["phi_c_Mx"],
            "anti_chg_pct": s["anti_chg_pct"], "anti_r_jin_pct": s["anti_r_jin_pct"],
            "inph_chg_pct": s["inph_chg_pct"],
            "tot_min_1e23": s["tot_flux_min_1e23"], "tot_max_1e23": s["tot_flux_max_1e23"],
            "alpha_min": s["alpha_min"], "beta_min": s["beta_min"], "beta_max": s["beta_max"],
        })
        print(f"  N={nb:3d} dt={dt_d:4.1f}d: Phi_c={s['phi_c_Mx']:.3e} d_min={s['anti_chg_pct']:+6.2f}% r_Jin={s['anti_r_jin_pct']:5.2f}% "
              f"F_min={s['tot_flux_min_1e23']:.4f}e23 F_max={s['tot_flux_max_1e23']:.4f}e23", flush=True)
    pd.DataFrame(conv_rows).to_csv(os.path.join(DATA_DIR, "smoluchowski_convergence.csv"), index=False)
    print(f"Done in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
