"""Observational PBH abundance constraints for extended mass functions.

Loads digitized published 95% CL monochromatic bounds from data/bounds/:
  - Subaru-HSC (Croon et al. 2020, arXiv:2007.12697, R90=0)
  - OGLE high-cadence (Mroz et al. 2024, arXiv:2410.06251)
  - OGLE 20-yr LMC (Mroz et al. 2024, arXiv:2403.02398): strict & relaxed (Han-Gould)
  - EROS-2 (Tisserand et al. 2007, astro-ph/0607207)
  - LVK early-binary perturbed bound (Vaskonen & Veermae 2020, arXiv:1908.09752)
  - LVK O1-O4a subsolar search (arXiv:2602.12115; note file units are %)

Also evaluates:
  - Carr et al. (2017, arXiv:1705.05567) extended-mass-function integral
    I_i = int [f_PBH(m) / f_max,i(m)] d ln m <= 1.
  - Direct early two-body PBH merger rate density at z=0 with the Hutsi et al.
    (2021, arXiv:2012.02786) suppression factor S = S_1 * S_2(z=0) (Eqs. 2-3, 7,
    23-24) and the Andres-Carcasona et al. (2026, arXiv:2605.15749) Eq. (11).
  - Conservative halo-uncertainty sensitivity on OGLE (3.44x and 6.03x relaxation
    for planetary-mass high-cadence per Morales-Zapien et al. 2026, arXiv:2610.30510).
"""
import os
import numpy as np
from scipy.special import gamma as gamma_fn, hyperu

SIGMA_M = 0.004  # Hutsi et al. (2021) rescaled matter variance


class ConstraintSet:
    def __init__(self, bounds_dir=None):
        if bounds_dir is None:
            bounds_dir = os.path.join(os.path.dirname(__file__), "data", "bounds")
        self.curves = {}

        def _load(fn, col=1, scale=1.0):
            arr = np.loadtxt(os.path.join(bounds_dir, fn), comments="#")
            m = arr[:, 0]
            f = arr[:, col] * scale
            idx = np.argsort(m)
            return m[idx], f[idx]

        self.curves["HSC"] = _load("pbh_HSC.txt", 1, 1.0)
        self.curves["OGLE_HC"] = _load("pbh_OGLE-highcadence.txt", 1, 1.0)
        self.curves["EROS"] = _load("pbh_EROS.txt", 1, 1.0)
        self.curves["OGLE20_strict"] = _load("pbh_OGLE.txt", 1, 1.0)
        self.curves["OGLE20_cautun"] = _load("pbh_OGLE.txt", 2, 1.0)
        self.curves["OGLE20_relaxed"] = _load("pbh_OGLE.txt", 3, 1.0)
        self.curves["LIGO_perturbed"] = _load("pbh_LIGO-perturbed.txt", 1, 1.0)
        self.curves["LVK_subsolar_O4a"] = _load("pbh_LIGO-subsolar-O1-O2-O3-O4a.txt", 1, 0.01)

    def f_max_at(self, name, m_grid):
        """Log-log interpolation of monochromatic bound f_max(m); returns +inf outside survey range."""
        m_tab, f_tab = self.curves[name]
        lnm = np.log(m_grid)
        lnmt = np.log(m_tab)
        lnft = np.log(np.maximum(f_tab, 1e-30))
        inside = (lnm >= lnmt[0]) & (lnm <= lnmt[-1])
        out = np.full_like(m_grid, np.inf, dtype=float)
        out[inside] = np.exp(np.interp(lnm[inside], lnmt, lnft))
        return out

    def emf_integral(self, name, m_grid, psi_f, weaken_factor=1.0):
        """Carr+17 extended-mass-function integral I = int [psi_f(m) / (w * f_max(m))] d ln m."""
        fmax = self.f_max_at(name, m_grid) * weaken_factor
        dlnm = np.log(m_grid[1] / m_grid[0])
        w = np.full_like(m_grid, dlnm)
        w[0] *= 0.5
        w[-1] *= 0.5
        ratio = np.where(np.isfinite(fmax), psi_f / fmax, 0.0)
        return float(np.sum(ratio * w))

    def eval_all(self, m_grid, psi_f, f_PBH, ogle_mode="relaxed", include_o4a_box=True):
        """Evaluate all constraints for a given mass function psi_f = df_PBH/dln m.

        Returns dict of Carr+17 integrals I_i (<= 1 allowed), direct early-binary
        merger rate R_LVK [Gpc^-3 yr^-1], and pass/fail flags.
        """
        ogle_key = {
            "strict": "OGLE20_strict",
            "cautun": "OGLE20_cautun",
            "relaxed": "OGLE20_relaxed",
        }[ogle_mode]

        I_hsc = self.emf_integral("HSC", m_grid, psi_f)
        I_ohc = self.emf_integral("OGLE_HC", m_grid, psi_f)
        I_eros = self.emf_integral("EROS", m_grid, psi_f)
        I_o20 = self.emf_integral(ogle_key, m_grid, psi_f)
        I_ligo_p = self.emf_integral("LIGO_perturbed", m_grid, psi_f)
        I_sub = self.emf_integral("LVK_subsolar_O4a", m_grid, psi_f)

        # Conservative halo/clustering sensitivity envelopes informed by Morales-Zapien et al. (2026, arXiv:2610.30510):
        # 3.44x (benchmark) / 6.03x (stress) weakening on planetary-mass OGLE_HC comes from *primordial clustering*
        # (Ly-alpha bounded), while ~1.16x on 20-yr relaxed comes from clustering (~6x on strict 20-yr is halo+stellar model).
        I_ohc_cons = self.emf_integral("OGLE_HC", m_grid, psi_f, weaken_factor=3.44)
        I_ohc_stress = self.emf_integral("OGLE_HC", m_grid, psi_f, weaken_factor=6.03)
        I_o20_cons = self.emf_integral("OGLE20_relaxed", m_grid, psi_f, weaken_factor=1.16)

        # Approximate O4a agnostic solar-mass bound summary from 2605.15749 Sec. 3:
        # for log-normal in 2-20 M_sun, f_PBH <= 1e-3 (sigma~0.6), 1e-2 (sigma~1.0), 1e-1 (sigma~1.5)
        # Compute fraction in [1, 100] M_sun and direct two-body merger rate
        dlnm = np.log(m_grid[1] / m_grid[0])
        wm = np.full_like(m_grid, dlnm)
        wm[0] *= 0.5
        wm[-1] *= 0.5
        f_lvk_band = float(np.sum(psi_f[(m_grid >= 1.0) & (m_grid <= 100.0)] * wm[(m_grid >= 1.0) & (m_grid <= 100.0)]))
        R_lvk_band = early_binary_merger_rate(m_grid, psi_f, f_PBH, m_lo=5.0, m_hi=100.0)

        ml_max = max(I_hsc, I_ohc, I_eros, I_o20)
        ml_sum = I_hsc + I_ohc + I_eros + I_o20
        gw_max = max(I_ligo_p, I_sub)
        # Direct rate check: GWTC-3/4 local total BBH rate upper edge ~ 50 Gpc^-3 yr^-1
        pass_dm = f_PBH <= 1.0
        pass_ml_per = ml_max <= 1.0
        pass_ml_sum = ml_sum <= 1.0
        pass_gw = gw_max <= 1.0 and (R_lvk_band <= 50.0 if include_o4a_box else True)
        pass_all = pass_dm and pass_ml_per and pass_gw

        return {
            "f_PBH": f_PBH,
            "I_HSC": I_hsc,
            "I_OGLE_HC": I_ohc,
            "I_OGLE_HC_cons34": I_ohc_cons,
            "I_OGLE_HC_stress60": I_ohc_stress,
            "I_EROS": I_eros,
            "I_OGLE20": I_o20,
            "I_OGLE20_cons12": I_o20_cons,
            "I_LIGO_pert": I_ligo_p,
            "I_LVK_subsolar_O4a": I_sub,
            "f_1_100": f_lvk_band,
            "R_BBH_5_100_Gpc3yr": R_lvk_band,
            "ML_max": ml_max,
            "ML_sum": ml_sum,
            "GW_max": gw_max,
            "pass_DM": pass_dm,
            "pass_ML_per": pass_ml_per,
            "pass_ML_sum": pass_ml_sum,
            "pass_GW": pass_gw,
            "pass_all": pass_all,
        }


def hutsi_S1_vec(f_PBH, M_tot, m_mean, m2_over_m1sq):
    """Vectorized Hutsi et al. (2021, arXiv:2012.02786) Eqs. (3), (23), (24) suppression S_1.

    Evaluates hyperu() once for the scalar f_PBH instead of per M_tot entry.
    """
    M_arr = np.asarray(M_tot, dtype=float)
    if f_PBH <= 0.0 or m_mean <= 0.0:
        return np.ones_like(M_arr)
    x = 5.0 * f_PBH**2 / (6.0 * SIGMA_M**2)
    a = 21.0 / 74.0
    pref_u = gamma_fn(29.0 / 37.0) / np.sqrt(np.pi)
    if x > 1e4:
        Ux_scaled = 1.0 - a * (a + 0.5) / x
        C = m2_over_m1sq * (6.0 / 5.0) * (pref_u ** (74.0 / 21.0)) * (Ux_scaled ** (74.0 / 21.0))
    else:
        U_val = float(hyperu(a, 0.5, x))
        denom = (pref_u * U_val) ** (-74.0 / 21.0) - 1.0
        C = (f_PBH**2 * m2_over_m1sq / SIGMA_M**2) / max(denom, 1e-30)
    Nbar = (M_arr / m_mean) * f_PBH / (f_PBH + SIGMA_M)
    pref = np.sqrt(np.pi) * (5.0 / 6.0) ** a / gamma_fn(29.0 / 37.0)
    base = m2_over_m1sq / (Nbar + C) + (SIGMA_M / f_PBH) ** 2
    return np.minimum(pref * (base ** (-a)) * np.exp(-np.minimum(Nbar, 700.0)), 1.0)


def hutsi_S1(f_PBH, M_tot, m_mean, m2_over_m1sq):
    """Scalar wrapper around hutsi_S1_vec."""
    return float(hutsi_S1_vec(f_PBH, float(M_tot), m_mean, m2_over_m1sq))


def hutsi_S2_z0(f_PBH):
    """Hutsi et al. (2021, arXiv:2012.02786) Eq. (7) halo-disruption suppression S_2(z=0)."""
    if f_PBH <= 1e-12:
        return 1.0
    val = 9.6e-3 * (f_PBH ** (-0.65)) * np.exp(0.03 * (np.log(f_PBH)) ** 2)
    return float(min(1.0, val))


def early_binary_merger_rate(m_grid, psi_f, f_PBH, m_lo=5.0, m_hi=100.0, n_sub=40):
    """Direct z=0 early two-body PBH merger rate in [m_lo, m_hi] [Gpc^-3 yr^-1].

    Uses Andres-Carcasona et al. (2026, arXiv:2605.15749) Eq. (11) with Hutsi et al. (2021)
    suppression S = S_1 * S_2(z=0). Note psi(m) = psi_f(m) / f_PBH so int psi d ln m = 1.
    """
    if f_PBH < 1e-12:
        return 0.0
    dlnm = np.log(m_grid[1] / m_grid[0])
    wm = np.full_like(m_grid, dlnm)
    wm[0] *= 0.5
    wm[-1] *= 0.5
    psi = psi_f / f_PBH
    # Moments of number density n(m) ~ psi(m) / m:
    # <m> = int psi dlnm / int (psi/m) dlnm ; <m^2> = int m psi dlnm / int (psi/m) dlnm
    n_tot = float(np.sum((psi / m_grid) * wm))
    if n_tot <= 0.0:
        return 0.0
    m_mean = 1.0 / n_tot
    m2_mean = float(np.sum((m_grid * psi) * wm)) / n_tot
    m2_over_m1sq = m2_mean / (m_mean**2)
    S2 = hutsi_S2_z0(f_PBH)

    # Subsample [m_lo, m_hi] where psi_f is nonzero for fast 2D integral
    sel = (m_grid >= m_lo) & (m_grid <= m_hi) & (psi_f > 1e-30)
    if np.count_nonzero(sel) < 1:
        return 0.0
    ms = m_grid[sel]
    ps = psi[sel]
    if len(ms) > n_sub:
        idx = np.linspace(0, len(ms) - 1, n_sub, dtype=int)
        ms = ms[idx]
        ps = ps[idx]
        ln_ms = np.log(ms)
        dln_edges = np.diff(ln_ms)
        ws = np.zeros_like(ln_ms)
        ws[0] = 0.5 * dln_edges[0]
        ws[-1] = 0.5 * dln_edges[-1]
        if len(ms) > 2:
            ws[1:-1] = 0.5 * (dln_edges[:-1] + dln_edges[1:])
    else:
        ws = wm[sel]

    m1 = ms[:, None]
    m2 = ms[None, :]
    M = m1 + m2
    eta = m1 * m2 / (M**2)
    S1 = hutsi_S1_vec(f_PBH, M, m_mean, m2_over_m1sq)
    # Note dR/(dm1 dm2) * dm1 dm2 = dR/(dm1 dm2) * m1 m2 dlnm1 dlnm2
    ker = 1.6e6 * (f_PBH ** (53.0 / 37.0)) * (M ** (-32.0 / 37.0)) * (eta ** (-34.0 / 37.0)) * S1 * S2
    return float(np.sum(ker * (ps * ws)[:, None] * (ps * ws)[None, :]))
