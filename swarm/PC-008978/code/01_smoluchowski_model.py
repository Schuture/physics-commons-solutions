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

Active-region (AR) exclusion for like-for-like comparison with Jin et al. (2026, ApJS 283, 33)
Table 1 monthly quiet-region flux ranges (which apply a 120 G, >=80 px AR mask and whose
cataloged quiet-region structures reach 4.2e20 Mx):
  - Primary quiet-Sun upper flux cut: Phi <= PHI_QR_MAX_DEFAULT = 4.2e20 Mx
  - Full cut-sensitivity ladder tested across Phi_cut in {1e20, 2e20, 3e20, 4.2e20, 6e20, 1e21, 1e22} Mx,
    plus fractional bin-edge integration, smooth transition masks across [1e20, 4.2e20] Mx,
    and dynamical AR source truncation (S_AR restricted to Phi <= 4.2e20 Mx).
  - Both antiphase-drop definitions reported:
      d_min = (F_anti,max - F_anti,min) / F_anti,min  (relative to solar minimum)
      r_Jin = (F_anti,min - F_anti,max) / F_anti,max  (relative to solar maximum, Fig. 10c)
"""
from concurrent.futures import ProcessPoolExecutor
import os
import time
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.sparse import csr_matrix

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(BASE_DIR, "data")

# Primary observational active-region exclusion proxy matching Jin et al. (2026)'s
# maximum cataloged quiet-region structure flux (4.2e20 Mx after 120 G, >=80 px AR masking).
PHI_QR_MAX_DEFAULT = 4.2e20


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

    def make_source(self, total_flux_rate_mx_per_day, log10_mu, log10_sig,
                    power_slope=None, phi_upper_trunc=None):
        l10 = np.log10(self.phi)
        if power_slope is None:
            prof = np.exp(-0.5 * ((l10 - log10_mu) / log10_sig) ** 2)
        else:
            prof = np.where((l10 >= log10_mu) & (l10 <= log10_sig), self.phi ** (power_slope + 1.0), 0.0)
        if phi_upper_trunc is not None:
            prof = np.where(self.phi <= phi_upper_trunc, prof, 0.0)
        flx = np.sum(prof * self.phi)
        if flx <= 0:
            return np.zeros(self.N)
        return prof * (0.5 * total_flux_rate_mx_per_day / flx)

    def make_qr_weights(self, rule="cut_4.2e20"):
        """
        Return per-bin quiet-region inclusion weights w_qr in [0, 1] for active-region exclusion:
          - sharp flux cut 'cut_<val>' (bin center Phi_i <= val)
          - fractional log-edge cut 'cut_4.2e20_frac'
          - smooth compact-vs-diffuse masks across [1e20, 4.2e20] Mx:
              'smooth_ramp_1e20_4.2e20' (log-linear ramp 1 -> 0)
              'smooth_logistic_2.5e20'  (1 / (1 + (Phi / 2.5e20)^3))
          - 'uncut_1.0e22' (all bins up to 1e22 Mx)
        """
        if isinstance(rule, (int, float)):
            return (self.phi <= float(rule)).astype(np.float64)
        if rule == "uncut_1.0e22":
            return np.ones(self.N, dtype=np.float64)
        if rule == "cut_4.2e20_frac":
            cut = 4.2e20
            return np.clip((np.log(cut) - np.log(self.edges[:-1])) /
                           (np.log(self.edges[1:]) - np.log(self.edges[:-1])), 0.0, 1.0)
        if rule == "smooth_ramp_1e20_4.2e20":
            lphi = np.log10(self.phi)
            return np.clip((np.log10(4.2e20) - lphi) / (np.log10(4.2e20) - np.log10(1.0e20)), 0.0, 1.0)
        if rule == "smooth_logistic_2.5e20":
            return 1.0 / (1.0 + (self.phi / 2.5e20) ** 3.0)
        if rule.startswith("cut_"):
            cut = float(rule.split("_", 1)[1])
            return (self.phi <= cut).astype(np.float64)
        raise ValueError(f"Unknown QR weight rule: {rule}")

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
    and ~1e-4 on raw monthly SILSO while running ~20x faster.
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
            for it in range(6):
                fy = fn if it == 0 else model.rhs(y, Sm)
                res = y - n - 0.5 * h * (fy + fn)
                if float(np.linalg.norm(res)) < 1e-11 * max(1.0, float(np.linalg.norm(y))):
                    break
                dy = np.linalg.solve(model._eye - 0.5 * h * model.jac(y), -res)
                y = np.maximum(y + dy, 0.0)
            n = y
        snaps[i] = n
    return snaps


def summarize_run(model, snaps, acts, tag="", phi_qr_max=PHI_QR_MAX_DEFAULT):
    """
    Compute per-bin correlation r(Phi), Phi_c, both antiphase-drop metrics (d_min & r_Jin),
    quiet-Sun flux totals under active-region exclusion (Phi <= phi_qr_max, plus uncut totals), and DPL.
    If phi_qr_max is None, tot_flux uses the full grid (still reporting tot_ratio_qr42 alongside).
    """
    flux_bin = 2.0 * snaps * model.phi[None, :]
    tot_flux_uncut = np.sum(flux_bin, axis=1)
    w_qr42 = (model.phi <= PHI_QR_MAX_DEFAULT).astype(np.float64)
    tot_flux_qr42 = flux_bin @ w_qr42
    if phi_qr_max is None:
        w_qr = np.ones(model.N, dtype=np.float64)
        tot_flux = tot_flux_uncut
        phi_hi_inph = 1e21
    else:
        w_qr = (model.phi <= float(phi_qr_max)).astype(np.float64)
        tot_flux = flux_bin @ w_qr
        phi_hi_inph = float(phi_qr_max)

    ac = acts - np.mean(acts)
    ac_sd = np.std(ac)
    fc = flux_bin - np.mean(flux_bin, axis=0, keepdims=True)
    f_sd = np.std(fc, axis=0)
    corr = np.divide(np.mean(fc * ac[:, None], axis=0), f_sd * ac_sd,
                     out=np.zeros_like(f_sd), where=(f_sd > 1e-30) & (ac_sd > 1e-30))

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

    anti_bins = (corr < -0.1) & (model.phi >= 1e17) & (model.phi <= phi_hi_inph)
    inph_bins = (corr > 0.1) & (model.phi >= 1e17) & (model.phi <= phi_hi_inph)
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
    tot_min_u = float(np.mean(tot_flux_uncut[m_min]))
    tot_max_u = float(np.mean(tot_flux_uncut[m_max]))
    tot_min_42 = float(np.mean(tot_flux_qr42[m_min]))
    tot_max_42 = float(np.mean(tot_flux_qr42[m_max]))

    n_min = np.mean(snaps[m_min], axis=0)
    n_max = np.mean(snaps[m_max], axis=0)
    dpl_min = fit_smooth_dpl(model.phi, n_min, model.dlog, phi_lo=5e17, phi_hi=1e21)
    dpl_max = fit_smooth_dpl(model.phi, n_max, model.dlog, phi_lo=5e17, phi_hi=1e21)
    return {
        "tag": tag,
        "tot_flux_min_1e23": tot_min / 1e23,
        "tot_flux_max_1e23": tot_max / 1e23,
        "tot_ratio": tot_max / max(tot_min, 1e-30),
        "tot_flux_uncut_min_1e23": tot_min_u / 1e23,
        "tot_flux_uncut_max_1e23": tot_max_u / 1e23,
        "tot_ratio_uncut": tot_max_u / max(tot_min_u, 1e-30),
        "tot_ratio_qr42": tot_max_42 / max(tot_min_42, 1e-30),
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
        "corr": corr, "rel_chg": rel_chg, "tot_flux": tot_flux, "tot_flux_uncut": tot_flux_uncut,
        "flux_bin": flux_bin, "n_min": n_min, "n_max": n_max,
    }


def window_metrics(model, snaps, acts, mask, anti_bins_ref=None,
                   phi_qr_max=PHI_QR_MAX_DEFAULT, bin_weights=None):
    """
    Evaluate extreme-month (Jin+2026 Table 1 / Sec. 5) and 15%-quantile metrics on a time window,
    applying the stated quiet-Sun active-region exclusion (default Phi <= 4.2e20 Mx, or custom bin_weights).
    Also reports uncut totals (up to 1e22 Mx) for direct comparison.
    """
    flux_bin = 2.0 * snaps * model.phi[None, :]
    fb = flux_bin[mask]
    if bin_weights is not None:
        w_qr = np.asarray(bin_weights, dtype=np.float64)
        phi_hi_mask = np.max(model.phi[w_qr > 0]) if np.any(w_qr > 0) else 1e22
    elif phi_qr_max is None:
        w_qr = np.ones(model.N, dtype=np.float64)
        phi_hi_mask = 1e22
    else:
        w_qr = (model.phi <= float(phi_qr_max)).astype(np.float64)
        phi_hi_mask = float(phi_qr_max)

    tf = fb @ w_qr
    tf_uncut = np.sum(fb, axis=1)
    ac = acts[mask]
    ac0 = ac - ac.mean()
    fc0 = fb - fb.mean(axis=0, keepdims=True)
    sd_f = np.std(fc0, axis=0)
    ac_sd = float(np.std(ac0))
    corr = np.divide(np.mean(fc0 * ac0[:, None], axis=0), sd_f * ac_sd,
                     out=np.zeros_like(sd_f), where=(sd_f > 1e-30) & (ac_sd > 1e-30))

    phi_c = np.nan
    idx = np.flatnonzero(model.phi >= 5e17)
    for k in range(len(idx) - 1):
        i0, i1 = idx[k], idx[k + 1]
        if corr[i0] < 0 and corr[i1] >= 0:
            w = -corr[i0] / (corr[i1] - corr[i0])
            phi_c = float(np.exp(np.log(model.phi[i0]) * (1 - w) + np.log(model.phi[i1]) * w))
            break

    if anti_bins_ref is None:
        anti_b = (corr < -0.1) & (model.phi >= 1e17) & (model.phi <= phi_hi_mask)
        inph_b = (corr > 0.1) & (model.phi >= 1e17) & (model.phi <= phi_hi_mask)
    else:
        anti_b, inph_b = anti_bins_ref
    f_anti = fb @ (w_qr * anti_b.astype(np.float64))
    f_inph = fb @ (w_qr * inph_b.astype(np.float64))

    t_min_e, t_max_e = float(tf.min()), float(tf.max())
    tu_min_e, tu_max_e = float(tf_uncut.min()), float(tf_uncut.max())
    a_hi_e, a_lo_e = float(f_anti.max()), float(f_anti.min())
    i_lo_e, i_hi_e = float(f_inph.min()), float(f_inph.max())

    qm = ac <= np.quantile(ac, 0.15)
    qx = ac >= np.quantile(ac, 0.85)
    t_min_q, t_max_q = float(tf[qm].mean()), float(tf[qx].mean())
    tu_min_q, tu_max_q = float(tf_uncut[qm].mean()), float(tf_uncut[qx].mean())
    a_min_q, a_max_q = float(f_anti[qm].mean()), float(f_anti[qx].mean())
    i_min_q, i_max_q = float(f_inph[qm].mean()), float(f_inph[qx].mean())

    return {
        "phi_c": phi_c, "bins": (anti_b, inph_b),
        "a_max_ext": float(ac.max()), "a_max_q15": float(ac[qx].mean()),
        # Visible-hemisphere = 0.5 * full-Sun (in 10^22 Mx, directly matching Jin+2026 Table 1)
        "tot_ext_min_vis_1e22": 0.5 * t_min_e / 1e22,
        "tot_ext_max_vis_1e22": 0.5 * t_max_e / 1e22,
        "tot_ext_rat": t_max_e / max(t_min_e, 1e-30),
        "tot_ext_rat_uncut": tu_max_e / max(tu_min_e, 1e-30),
        "tot_ext_varfrac_pct": (t_max_e - t_min_e) / max(t_max_e, 1e-30) * 100.0,
        "tot_q_min_1e23": t_min_q / 1e23,
        "tot_q_max_1e23": t_max_q / 1e23,
        "tot_q_rat": t_max_q / max(t_min_q, 1e-30),
        "tot_q_rat_uncut": tu_max_q / max(tu_min_q, 1e-30),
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


def _grid_worker(args):
    """Run one (forcing, far, q, trunc_ar) CN8 integration for parallel 2-core execution."""
    base_kw, F_ssd, forcing_name, far, qv, acts_u, phi_ar_trunc = args
    m = SmoluchowskiQS(**base_kw)
    S_ssd = m.make_source(F_ssd, 17.8, 0.35)
    S_ar_g = m.make_source(F_ssd * far, 20.1, 0.45, phi_upper_trunc=phi_ar_trunc)
    sn = run_cycle_cn(m, S_ssd, S_ar_g, acts_u, q_quench=qv, b_sat=0.8, nsub=8)
    return forcing_name, far, qv, sn


def match_ar_cut_summary(m, snaps_dict, acts_u, m_hmi, m_c24, m_c25, far_vals, q_vals,
                         forcing_name, rule_name, w_qr, b_sat=0.8):
    """
    Solve jointly for (F_AR/F_SSD, q_req) matching Jin et al. (2026) Table 1 flux ratios
    (C24: 2.40x, C25: 2.91x) and Sec. 5 antiphase drops (C24: d_min=-20.59%, r_Jin=25.93%;
    C25: d_min=-23.53%, r_Jin=30.77%) under a given quiet-region weight vector w_qr.
    """
    r24_targ, d24_targ = 0.7 / 2.7 * 100.0, 0.7 / 3.4 * 100.0
    r25_targ, d25_targ = 0.8 / 2.6 * 100.0, 0.8 / 3.4 * 100.0

    c24_rats, c25_rats = [], []
    q24s, q25s, s24_ds, s25_ds, s24_rs, s25_rs = [], [], [], [], [], []
    f24_min_l, f24_max_l, f25_min_l, f25_max_l, pcs = [], [], [], [], []
    a24_max = float(acts_u[m_c24].max())
    a25_max = float(acts_u[m_c25].max())

    for far in far_vals:
        rj24, rj25, rt24, rt25 = [], [], [], []
        fmin24, fmax24, fmin25, fmax25 = [], [], [], []
        d0_24 = d0_25 = r0_24 = r0_25 = pc0 = 0.0
        for qv in q_vals:
            sn = snaps_dict[(forcing_name, far, qv)]
            sh = window_metrics(m, sn, acts_u, m_hmi, bin_weights=w_qr)
            s24 = window_metrics(m, sn, acts_u, m_c24, anti_bins_ref=sh["bins"], bin_weights=w_qr)
            s25 = window_metrics(m, sn, acts_u, m_c25, anti_bins_ref=sh["bins"], bin_weights=w_qr)
            rj24.append(s24["anti_ext_rjin_pct"]); rj25.append(s25["anti_ext_rjin_pct"])
            rt24.append(s24["tot_ext_rat"]); rt25.append(s25["tot_ext_rat"])
            fmin24.append(s24["tot_ext_min_vis_1e22"]); fmax24.append(s24["tot_ext_max_vis_1e22"])
            fmin25.append(s25["tot_ext_min_vis_1e22"]); fmax25.append(s25["tot_ext_max_vis_1e22"])
            if qv == 0.0:
                d0_24, d0_25 = abs(s24["anti_ext_dmin_pct"]), abs(s25["anti_ext_dmin_pct"])
                r0_24, r0_25 = s24["anti_ext_rjin_pct"], s25["anti_ext_rjin_pct"]
                pc0 = sh["phi_c"]

        def _iq(vals, targ):
            if targ <= vals[0]:
                return 0.0
            if targ > vals[-1]:
                return np.nan
            return float(np.interp(targ, vals, q_vals))

        q24 = _iq(rj24, r24_targ)
        q25 = _iq(rj25, r25_targ)
        c24_rats.append(float(np.interp(q24, q_vals, rt24)) if np.isfinite(q24) else np.nan)
        c25_rats.append(float(np.interp(q25, q_vals, rt25)) if np.isfinite(q25) else np.nan)
        f24_min_l.append(float(np.interp(q24, q_vals, fmin24)) if np.isfinite(q24) else np.nan)
        f24_max_l.append(float(np.interp(q24, q_vals, fmax24)) if np.isfinite(q24) else np.nan)
        f25_min_l.append(float(np.interp(q25, q_vals, fmin25)) if np.isfinite(q25) else np.nan)
        f25_max_l.append(float(np.interp(q25, q_vals, fmax25)) if np.isfinite(q25) else np.nan)
        q24s.append(q24); q25s.append(q25); pcs.append(pc0)
        s24_ds.append(min(100.0, d0_24 / d24_targ * 100.0))
        s25_ds.append(min(100.0, d0_25 / d25_targ * 100.0))
        s24_rs.append(min(100.0, r0_24 / r24_targ * 100.0))
        s25_rs.append(min(100.0, r0_25 / r25_targ * 100.0))

    fars_arr = np.asarray(far_vals, dtype=float)
    def _match(rats, target_rat, q_arr, sd_arr, sr_arr, fmin_arr, fmax_arr, a_max):
        rats_a = np.asarray(rats, dtype=float)
        ok = np.isfinite(rats_a)
        max_r = float(np.nanmax(rats_a)) if np.any(ok) else np.nan
        min_r = float(np.nanmin(rats_a)) if np.any(ok) else np.nan
        if not np.any(ok) or not (min_r <= target_rat <= max_r):
            return dict(reached=False, max_rat=max_r, far=np.nan, q_req=np.nan, q_eff=np.nan,
                        surf_d=np.nan, surf_r=np.nan, fmin_vis=np.nan, fmax_vis=np.nan, phi_c=np.nan)
        f_ok, r_ok = fars_arr[ok], rats_a[ok]
        far_m = float(np.interp(target_rat, r_ok, f_ok))
        qm = float(np.interp(far_m, f_ok, np.asarray(q_arr)[ok]))
        qeff = 100.0 * qm * a_max / (a_max + b_sat)
        sdm = float(np.interp(far_m, f_ok, np.asarray(sd_arr)[ok]))
        srm = float(np.interp(far_m, f_ok, np.asarray(sr_arr)[ok]))
        fmin_m = float(np.interp(far_m, f_ok, np.asarray(fmin_arr)[ok]))
        fmax_m = float(np.interp(far_m, f_ok, np.asarray(fmax_arr)[ok]))
        pcm = float(np.interp(far_m, f_ok, np.asarray(pcs)[ok]))
        return dict(reached=True, max_rat=max_r, far=far_m, q_req=qm, q_eff=qeff,
                    surf_d=sdm, surf_r=srm, fmin_vis=fmin_m, fmax_vis=fmax_m, phi_c=pcm)

    m24 = _match(c24_rats, 2.40, q24s, s24_ds, s24_rs, f24_min_l, f24_max_l, a24_max)
    m25 = _match(c25_rats, 2.91, q25s, s25_ds, s25_rs, f25_min_l, f25_max_l, a25_max)
    return {
        "forcing": forcing_name, "ar_rule": rule_name,
        "c24_reached": m24["reached"], "c24_max_rat_at_far25": m24["max_rat"],
        "c24_far_match": m24["far"], "c24_q_req": m24["q_req"], "c24_q_eff_pct": m24["q_eff"],
        "c24_surf_dmin_pct": m24["surf_d"], "c24_surf_rjin_pct": m24["surf_r"],
        "c24_fmin_vis_1e22": m24["fmin_vis"], "c24_fmax_vis_1e22": m24["fmax_vis"],
        "c25_reached": m25["reached"], "c25_max_rat_at_far25": m25["max_rat"],
        "c25_far_match": m25["far"], "c25_q_req": m25["q_req"], "c25_q_eff_pct": m25["q_eff"],
        "c25_surf_dmin_pct": m25["surf_d"], "c25_surf_rjin_pct": m25["surf_r"],
        "c25_fmin_vis_1e22": m25["fmin_vis"], "c25_fmax_vis_1e22": m25["fmax_vis"],
        "phi_c_hmi_at_c25_Mx": m25["phi_c"],
    }


def main():
    t0 = time.time()
    n_workers = min(2, os.cpu_count() or 1)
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
          f"HMI={m_hmi.sum()} mo (C24={m_c24.sum()}, C25={m_c25.sum()}), workers={n_workers}")

    # Baseline parameters calibrated to target quiet-Sun flux scale, HMI crossover ~1.1e19 Mx,
    # and antiphase drop (so baseline Phi_c is a calibration fit, not an independent prediction).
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
    #    Reports primary AR-excluded (Phi <= 4.2e20 Mx) totals alongside uncut totals.
    print(f"\n[BASELINE RK4 Q-SWEEP] (13-mo smoothed SILSO, 371 mo, F_AR/F_SSD=0.875, QR cut={PHI_QR_MAX_DEFAULT:.1e} Mx):")
    q_rows = []
    saved_runs = {}
    for qv in [0.0, 0.15, 0.25, 0.30, 0.50, 0.75]:
        snaps = run_cycle(m, S_ssd, S_ar, acts_s, dt_days=5.0, q_quench=qv, b_sat=0.8)
        s = summarize_run(m, snaps, acts_s, tag=f"q={qv:.2f}", phi_qr_max=PHI_QR_MAX_DEFAULT)
        saved_runs[qv] = s
        row = {k: v for k, v in s.items() if np.isscalar(v) or isinstance(v, (str, float, int))}
        q_rows.append(row)
        print(f"  q={qv:.2f}: F_QR=[{s['tot_flux_min_1e23']:.2f}, {s['tot_flux_max_1e23']:.2f}]e23 ({s['tot_ratio']:.2f}x; uncut {s['tot_ratio_uncut']:.2f}x) | "
              f"Phi_c={s['phi_c_Mx']:.2e} | d_min={s['anti_chg_pct']:+6.2f}% r_Jin={s['anti_r_jin_pct']:5.2f}% | "
              f"f_anti=[{s['anti_flux_frac_min']*100:.1f}%->{s['anti_flux_frac_max']*100:.1f}%] | inph={s['inph_chg_pct']:+6.1f}%", flush=True)
    pd.DataFrame(q_rows).to_csv(os.path.join(DATA_DIR, "smoluchowski_q_sweep.csv"), index=False)

    # Cross-check CN8 vs RK4 on baseline q=0 (smoothed)
    sn_cn0 = run_cycle_cn(m, S_ssd, S_ar, acts_s, q_quench=0.0, b_sat=0.8, nsub=8)
    s_cn0 = summarize_run(m, sn_cn0, acts_s, tag="cn8_check", phi_qr_max=PHI_QR_MAX_DEFAULT)
    cn_diff = abs(s_cn0["anti_chg_pct"] - saved_runs[0.0]["anti_chg_pct"]) / abs(saved_runs[0.0]["anti_chg_pct"])
    print(f"[CN8 vs RK4 CHECK] smoothed q=0 anti_chg rel_diff={cn_diff:.2e}, Phi_c rel_diff="
          f"{abs(s_cn0['phi_c_Mx'] - saved_runs[0.0]['phi_c_Mx'])/saved_runs[0.0]['phi_c_Mx']:.2e}", flush=True)
    assert cn_diff < 1e-5

    # Profiles for plotting: K0/3, 3*K0, raw monthly baseline (far=0.875) and raw monthly AR-cut matched (far=1.0)
    m_klo = SmoluchowskiQS(**{**base_kw, "K0": base_kw["K0"] / 3.0})
    sn_klo = run_cycle_cn(m_klo, m_klo.make_source(F_ssd, 17.8, 0.35), m_klo.make_source(F_ar, 20.1, 0.45), acts_s, q_quench=0.0)
    s_klo = summarize_run(m_klo, sn_klo, acts_s, tag="K0/3", phi_qr_max=PHI_QR_MAX_DEFAULT)
    m_khi = SmoluchowskiQS(**{**base_kw, "K0": base_kw["K0"] * 3.0})
    sn_khi = run_cycle_cn(m_khi, m_khi.make_source(F_ssd, 17.8, 0.35), m_khi.make_source(F_ar, 20.1, 0.45), acts_s, q_quench=0.0)
    s_khi = summarize_run(m_khi, sn_khi, acts_s, tag="3*K0", phi_qr_max=PHI_QR_MAX_DEFAULT)

    sn_raw_q0 = run_cycle_cn(m, S_ssd, S_ar, acts_m, q_quench=0.0, b_sat=0.8, nsub=8)
    s_raw_q0 = summarize_run(m, sn_raw_q0, acts_m, tag="raw_q0", phi_qr_max=PHI_QR_MAX_DEFAULT)
    sn_raw_far1 = run_cycle_cn(m, S_ssd, m.make_source(F_ssd * 1.0, 20.1, 0.45), acts_m, q_quench=0.0, b_sat=0.8, nsub=8)
    s_raw_far1 = summarize_run(m, sn_raw_far1, acts_m, tag="raw_far1_q0", phi_qr_max=PHI_QR_MAX_DEFAULT)

    np.savez_compressed(
        os.path.join(DATA_DIR, "smoluchowski_profiles.npz"),
        phi=m.phi, dlog=m.dlog, dec_yr=silso["dec_yr"].to_numpy(), acts=acts_s, acts_raw=acts_m,
        tot_flux_q0=saved_runs[0.0]["tot_flux"], tot_flux_uncut_q0=saved_runs[0.0]["tot_flux_uncut"],
        corr_q0=saved_runs[0.0]["corr"], rel_chg_q0=saved_runs[0.0]["rel_chg"],
        n_min_q0=saved_runs[0.0]["n_min"], n_max_q0=saved_runs[0.0]["n_max"],
        tot_flux_q3=saved_runs[0.3]["tot_flux"], corr_q3=saved_runs[0.3]["corr"],
        rel_chg_q3=saved_runs[0.3]["rel_chg"], n_min_q3=saved_runs[0.3]["n_min"], n_max_q3=saved_runs[0.3]["n_max"],
        tot_flux_raw_q0=s_raw_q0["tot_flux"], tot_flux_raw_uncut_q0=s_raw_q0["tot_flux_uncut"],
        tot_flux_raw_far1_q0=s_raw_far1["tot_flux"],
        corr_klo=s_klo["corr"], phi_c_klo=s_klo["phi_c_Mx"],
        corr_khi=s_khi["corr"], phi_c_khi=s_khi["phi_c_Mx"],
    )

    # 3. Full 371-month 2D attribution grid for BOTH 13-mo smoothed AND raw monthly SILSO
    print("\n[2D ATTRIBUTION GRIDS] (full 371 mo, smoothed_13mo & raw_monthly, CN8, QR cut=4.2e20 Mx):", flush=True)
    far_vals = [0.4, 0.6, 0.8, 0.875, 1.0, 1.1, 1.2, 1.4, 1.6, 1.8, 2.2, 2.5]
    q_vals = [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8]
    tasks = []
    for forcing_name, acts_u in [("smoothed_13mo", acts_s), ("raw_monthly", acts_m)]:
        for far in far_vals:
            for qv in q_vals:
                tasks.append((base_kw, F_ssd, forcing_name, far, qv, acts_u, None))

    snaps_all = {}
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for fn, far, qv, sn in ex.map(_grid_worker, tasks):
                snaps_all[(fn, far, qv)] = sn
    else:
        for t in tasks:
            fn, far, qv, sn = _grid_worker(t)
            snaps_all[(fn, far, qv)] = sn
    print(f"  Completed {len(snaps_all)} CN8 grid integrations in {time.time() - t0:.1f}s.", flush=True)

    # Primary HMI comparison table (with Phi <= 4.2e20 Mx active-region exclusion + uncut ratio columns)
    hmi_rows = []
    grid_legacy_rows = []
    w_42 = m.make_qr_weights("cut_4.2e20")
    for forcing_name, acts_u in [("smoothed_13mo", acts_s), ("raw_monthly", acts_m)]:
        for far in far_vals:
            for qv in q_vals:
                sn = snaps_all[(forcing_name, far, qv)]
                sf = window_metrics(m, sn, acts_u, m_full, bin_weights=w_42)
                sh = window_metrics(m, sn, acts_u, m_hmi, bin_weights=w_42)
                s24 = window_metrics(m, sn, acts_u, m_c24, anti_bins_ref=sh["bins"], bin_weights=w_42)
                s25 = window_metrics(m, sn, acts_u, m_c25, anti_bins_ref=sh["bins"], bin_weights=w_42)
                hmi_rows.append({
                    "forcing": forcing_name, "q": qv, "far_ratio": far,
                    "phi_c_full_Mx": sf["phi_c"], "phi_c_hmi_Mx": sh["phi_c"],
                    "full_q_min_1e23": sf["tot_q_min_1e23"], "full_q_max_1e23": sf["tot_q_max_1e23"],
                    "full_q_rat": sf["tot_q_rat"], "full_q_rat_uncut": sf["tot_q_rat_uncut"],
                    "full_q_dmin_pct": sf["anti_q_dmin_pct"], "full_q_rjin_pct": sf["anti_q_rjin_pct"],
                    "full_inph_q_chg_pct": sf["inph_q_chg_pct"],
                    "hmi_q_rat": sh["tot_q_rat"], "hmi_q_dmin_pct": sh["anti_q_dmin_pct"],
                    "hmi_q_rjin_pct": sh["anti_q_rjin_pct"],
                    "c24_ext_min_vis_1e22": s24["tot_ext_min_vis_1e22"],
                    "c24_ext_max_vis_1e22": s24["tot_ext_max_vis_1e22"],
                    "c24_ext_rat": s24["tot_ext_rat"], "c24_ext_rat_uncut": s24["tot_ext_rat_uncut"],
                    "c24_ext_varfrac_pct": s24["tot_ext_varfrac_pct"],
                    "c24_ext_dmin_pct": s24["anti_ext_dmin_pct"], "c24_ext_rjin_pct": s24["anti_ext_rjin_pct"],
                    "c24_q_rat": s24["tot_q_rat"], "c24_q_dmin_pct": s24["anti_q_dmin_pct"],
                    "c24_q_rjin_pct": s24["anti_q_rjin_pct"], "c24_inph_varfrac_pct": s24["inph_ext_varfrac_pct"],
                    "c25_ext_min_vis_1e22": s25["tot_ext_min_vis_1e22"],
                    "c25_ext_max_vis_1e22": s25["tot_ext_max_vis_1e22"],
                    "c25_ext_rat": s25["tot_ext_rat"], "c25_ext_rat_uncut": s25["tot_ext_rat_uncut"],
                    "c25_ext_varfrac_pct": s25["tot_ext_varfrac_pct"],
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
                        "tot_ratio": sf["tot_q_rat"], "tot_ratio_uncut": sf["tot_q_rat_uncut"],
                        "c24_ext_rat": s24["tot_ext_rat"], "c25_ext_rat": s25["tot_ext_rat"],
                        "c24_ext_dmin_pct": s24["anti_ext_dmin_pct"], "c24_ext_rjin_pct": s24["anti_ext_rjin_pct"],
                        "c25_ext_dmin_pct": s25["anti_ext_dmin_pct"], "c25_ext_rjin_pct": s25["anti_ext_rjin_pct"],
                    })
    hdf = pd.DataFrame(hmi_rows)
    hdf.to_csv(os.path.join(DATA_DIR, "smoluchowski_hmi_comparison.csv"), index=False)
    pd.DataFrame(grid_legacy_rows).to_csv(os.path.join(DATA_DIR, "smoluchowski_2d_grid.csv"), index=False)

    # Attribution summary table at primary AR exclusion (Phi <= 4.2e20 Mx)
    def interp_q(sub, ycol, target):
        y = sub[ycol].to_numpy()
        x = sub["q"].to_numpy()
        if target <= y[0]:
            return 0.0
        if target > y[-1]:
            return np.nan
        return float(np.interp(target, y, x))

    attr_rows = []
    targets = [
        ("Full_q15_rJin30", "full_q_rjin_pct", "full_q_dmin_pct", "full_q_rat", "full_q_rat_uncut", "a_max_full_q15", 30.0, 30.0 / 1.3),
        ("C24_ext_Jin26",   "c24_ext_rjin_pct", "c24_ext_dmin_pct", "c24_ext_rat", "c24_ext_rat_uncut", "a_max_c24", 0.7 / 2.7 * 100.0, 0.7 / 3.4 * 100.0),
        ("C25_ext_Jin26",   "c25_ext_rjin_pct", "c25_ext_dmin_pct", "c25_ext_rat", "c25_ext_rat_uncut", "a_max_c25", 0.8 / 2.6 * 100.0, 0.8 / 3.4 * 100.0),
        ("C25_q15_rJin30",  "c25_q_rjin_pct",   "c25_q_dmin_pct",   "c25_q_rat",   "c25_ext_rat_uncut", "a_max_c25", 30.0, 30.0 / 1.3),
    ]
    for forcing_name in ["smoothed_13mo", "raw_monthly"]:
        for far in far_vals:
            sub = hdf[(hdf["forcing"] == forcing_name) & (hdf["far_ratio"] == far)].sort_values("q")
            r0 = sub[sub["q"] == 0.0].iloc[0]
            for tname, rcol, dcol, ratcol, ratucol, acol, r_targ, d_targ in targets:
                qr = interp_q(sub, rcol, r_targ)
                rat_at_q = float(np.interp(qr, sub["q"], sub[ratcol])) if np.isfinite(qr) else np.nan
                ratu_at_q = float(np.interp(qr, sub["q"], sub[ratucol])) if np.isfinite(qr) else np.nan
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
                    "tot_rat_uncut_at_qreq": ratu_at_q,
                    "surf_share_dmin_pct": surf_d_pct, "quench_share_dmin_pct": 100.0 - surf_d_pct,
                    "surf_share_rjin_pct": surf_r_pct, "quench_share_rjin_pct": 100.0 - surf_r_pct,
                })
    adf = pd.DataFrame(attr_rows)
    adf.to_csv(os.path.join(DATA_DIR, "smoluchowski_attribution_summary.csv"), index=False)

    print("\n[ATTRIBUTION SUMMARY — Primary AR Exclusion Phi <= 4.2e20 Mx]:")
    for fn in ["smoothed_13mo", "raw_monthly"]:
        print(f"  Forcing: {fn}")
        for tname in ["Full_q15_rJin30", "C24_ext_Jin26", "C25_ext_Jin26"]:
            sub = adf[(adf["forcing"] == fn) & (adf["target"] == tname)]
            line = f"    {tname:16s}:"
            for far in [0.4, 0.875, 1.0, 1.2, 1.6, 1.8]:
                r = sub[sub["far_ratio"] == far].iloc[0]
                line += f" far={far}:q={r['q_req']:.3f}({r['tot_rat_at_qreq']:.2f}x,surf={r['surf_share_dmin_pct']:.0f}%)"
            print(line)

    # 3b. Active-region exclusion sensitivity ladder (sharp cuts + fractional edge + smooth masks + dynamic S_AR trunc)
    print("\n[AR-EXCLUSION SENSITIVITY LADDER] (raw_monthly & smoothed_13mo):", flush=True)
    cut_rules = [
        "uncut_1.0e22", "cut_1.0e21", "cut_6.0e20", "cut_4.2e20", "cut_4.2e20_frac",
        "cut_3.0e20", "cut_2.0e20", "cut_1.0e20",
        "smooth_ramp_1e20_4.2e20", "smooth_logistic_2.5e20",
    ]
    cut_rows = []
    for forcing_name, acts_u in [("raw_monthly", acts_m), ("smoothed_13mo", acts_s)]:
        for rname in cut_rules:
            w_qr = m.make_qr_weights(rname)
            row = match_ar_cut_summary(m, snaps_all, acts_u, m_hmi, m_c24, m_c25,
                                       far_vals, q_vals, forcing_name, rname, w_qr)
            cut_rows.append(row)
            print(f"  {forcing_name:13s} {rname:23s} | C24: far={row['c24_far_match']:5.3f} q={row['c24_q_req']:5.3f} "
                  f"(surf={row['c24_surf_dmin_pct']:5.1f}%, max={row['c24_max_rat_at_far25']:.2f}x) | "
                  f"C25: far={row['c25_far_match']:5.3f} q={row['c25_q_req']:5.3f} "
                  f"(surf={row['c25_surf_dmin_pct']:5.1f}%, max={row['c25_max_rat_at_far25']:.2f}x)", flush=True)

    # Dynamical AR source truncation check: restrict S_AR itself to Phi <= 4.2e20 Mx + observational cut 4.2e20
    dyn_fars = [0.6, 0.8, 0.875, 1.0, 1.1, 1.2, 1.4, 1.6, 1.8, 2.5]
    dyn_qs = [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5]
    dyn_tasks = [(base_kw, F_ssd, fn, far, qv, acts_u, PHI_QR_MAX_DEFAULT)
                 for fn, acts_u in [("raw_monthly", acts_m), ("smoothed_13mo", acts_s)]
                 for far in dyn_fars for qv in dyn_qs]
    snaps_dyn = {}
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for fn, far, qv, sn in ex.map(_grid_worker, dyn_tasks):
                snaps_dyn[(fn, far, qv)] = sn
    else:
        for t in dyn_tasks:
            fn, far, qv, sn = _grid_worker(t)
            snaps_dyn[(fn, far, qv)] = sn
    for forcing_name, acts_u in [("raw_monthly", acts_m), ("smoothed_13mo", acts_s)]:
        row = match_ar_cut_summary(m, snaps_dyn, acts_u, m_hmi, m_c24, m_c25,
                                   dyn_fars, dyn_qs, forcing_name, "dyn_trunc_S_AR_4.2e20", w_42)
        cut_rows.append(row)
        print(f"  {forcing_name:13s} {'dyn_trunc_S_AR_4.2e20':23s} | C24: far={row['c24_far_match']:5.3f} q={row['c24_q_req']:5.3f} "
              f"(surf={row['c24_surf_dmin_pct']:5.1f}%, max={row['c24_max_rat_at_far25']:.2f}x) | "
              f"C25: far={row['c25_far_match']:5.3f} q={row['c25_q_req']:5.3f} "
              f"(surf={row['c25_surf_dmin_pct']:5.1f}%, max={row['c25_max_rat_at_far25']:.2f}x)", flush=True)
    pd.DataFrame(cut_rows).to_csv(os.path.join(DATA_DIR, "smoluchowski_ar_cut_sensitivity.csv"), index=False)

    # 4. Pure q=0 sensitivity sweep (exact RK4 on 3-mo cadence, including K0 & joint-source factor-of-3 checks)
    #    Uses phi_qr_max=None for total system flux (preserving can_ratio=0 pileup check) while also saving tot_ratio_qr42.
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
        s = summarize_run(ms, sn, acts_g, tag=tag, phi_qr_max=None)
        sens_rows.append({k: v for k, v in s.items() if np.isscalar(v) or isinstance(v, (str, float, int))})
        print(f"  {tag:16s}: Phi_c={s['phi_c_Mx']:.3e} d_min={s['anti_chg_pct']:+6.2f}% r_Jin={s['anti_r_jin_pct']:5.2f}% "
              f"min_r={s['min_corr']:+.3f} max_r={s['max_corr']:+.3f} F_min={s['tot_flux_min_1e23']:.3f}e23 "
              f"(all {s['tot_ratio']:.2f}x, qr42 {s['tot_ratio_qr42']:.2f}x)", flush=True)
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
        s = summarize_run(mc, sn, acts_g, tag=f"N{nb}_dt{dt_d}", phi_qr_max=None)
        conv_rows.append({
            "n_bins": nb, "dt_days": dt_d, "phi_c_Mx": s["phi_c_Mx"],
            "anti_chg_pct": s["anti_chg_pct"], "anti_r_jin_pct": s["anti_r_jin_pct"],
            "inph_chg_pct": s["inph_chg_pct"],
            "tot_min_1e23": s["tot_flux_min_1e23"], "tot_max_1e23": s["tot_flux_max_1e23"],
            "tot_ratio_qr42": s["tot_ratio_qr42"],
            "alpha_min": s["alpha_min"], "beta_min": s["beta_min"], "beta_max": s["beta_max"],
        })
        print(f"  N={nb:3d} dt={dt_d:4.1f}d: Phi_c={s['phi_c_Mx']:.3e} d_min={s['anti_chg_pct']:+6.2f}% r_Jin={s['anti_r_jin_pct']:5.2f}% "
              f"F_min={s['tot_flux_min_1e23']:.4f}e23 F_max={s['tot_flux_max_1e23']:.4f}e23 (qr42 {s['tot_ratio_qr42']:.3f}x)", flush=True)
    pd.DataFrame(conv_rows).to_csv(os.path.join(DATA_DIR, "smoluchowski_convergence.csv"), index=False)
    print(f"Done in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
