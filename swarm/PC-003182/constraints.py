"""Observational PBH abundance constraints for extended mass functions.

Loads digitized published 95% CL monochromatic and extended-mass-function bounds
from data/bounds/:
  - Subaru-HSC (Croon et al. 2020, arXiv:2007.12697, R90=0)
  - OGLE high-cadence (Mroz et al. 2024, arXiv:2410.06251)
  - OGLE 20-yr LMC (Mroz et al. 2024, arXiv:2403.02398): strict & relaxed (Han-Gould)
  - EROS-2 (Tisserand et al. 2007, astro-ph/0607207)
  - LVK early-binary perturbed bound (Vaskonen & Veermae 2020, arXiv:1908.09752)
  - Subsolar O1-O4a search by Kacanja, Soni, Akyuz & Nitz (2026, arXiv:2602.12115;
    independent PyCBC search of LIGO O1-O4a data, not LVK Collaboration):
      * Combined O1-O4a 90% CL merger-rate limits R_90(M_c) from
        pbh_Kacanja-subsolar-O1-O4a-rates.txt (converting to 95% CL via
        R_95 = [ln(20)/ln(10)] R_90 and <VT(M_c)> = ln(10)/R_90, and applying
        consistent Hutsi et al. 2021 binary-disruption suppression S = S_1 S_2
        plus the early 3-body channel).
      * Published 90% CL effective-fraction table f_tilde_PBH [%] from
        pbh_LIGO-subsolar-O1-O2-O3-O4a.txt (retained for sensitivity tests).
  - LVK O1-O4a resolvable-binary bounds (Andres-Carcasona et al. 2026,
    arXiv:2605.15749v2):
      * Fig. 1 astrophysics-only 95% CL upper limits (N < 3, 2+3-body) for
        monochromatic (sigma=0) and log-normal (sigma=0.6, 1.0, 1.5) mass
        functions vs number-weighted mean mass <m>.
      * Fig. 2 astrophysically agnostic 95% CL upper limits (SML and Random
        Subsets) for log-normal (sigma=0.6, 1.0, 1.5) mass functions vs <m>.

Also evaluates:
  - Carr et al. (2017, arXiv:1705.05567) extended-mass-function integral
    I_i = int [f_PBH(m) / f_max,i(m)] d ln m <= 1.
  - Direct early two-body PBH merger rate density at z=0 with the Hutsi et al.
    (2021, arXiv:2012.02786) suppression factor S = S_1 * S_2(z=0) (Eqs. 2-3, 7,
    23-24) and the Andres-Carcasona et al. (2026, arXiv:2605.15749) Eqs. (A.1)-(A.2).
  - Conservative halo/clustering sensitivity envelopes on OGLE (3.44x and 6.03x
    primordial-clustering relaxation for planetary-mass high-cadence and 1.16x
    clustering relaxation on relaxed 20-yr per Morales-Zapien et al. 2026,
    arXiv:2610.30510).
"""
import os
import numpy as np
from scipy.optimize import brentq
from scipy.special import gamma as gamma_fn, hyperu

SIGMA_M = 0.004       # Hutsi et al. (2021) rescaled matter variance
SIGMA_EQ_CH = 0.005   # Chen & Huang (2018) / Nitz & Wang (2022) matter variance
LN10 = float(np.log(10.0))       # -ln(1 - 0.90) = 2.302585...
LN20 = float(np.log(20.0))       # -ln(1 - 0.95) = 2.995732...
CL95_OVER_CL90 = LN20 / LN10     # 1.301030...


def _trapz_lnm_weights(m_grid):
    dlnm = np.log(m_grid[1] / m_grid[0])
    w = np.full_like(m_grid, dlnm, dtype=float)
    w[0] *= 0.5
    w[-1] *= 0.5
    return w


def mass_function_moments(m_grid, psi_f, f_PBH):
    """Compute moments of psi_f(m) = df_PBH/dln m in the arXiv:2605.15749 convention.

    For a log-normal psi(m) ~ exp(-ln^2(m/m_c)/(2 sigma^2)) normalized to
    int psi(m) dln m = 1, the number-weighted mean mass is
      <m> = [int (psi(m)/m) dln m]^{-1} = m_c exp(-sigma^2/2),
    and the mass-weighted mean and std of ln(m) are ln(m_c) and sigma.
    """
    wm = _trapz_lnm_weights(m_grid)
    m_peak = float(m_grid[int(np.argmax(psi_f))]) if f_PBH > 0.0 else 0.0
    sel_06 = (m_grid >= 0.6) & (m_grid <= 100.0)
    sel_14 = (m_grid >= 1.4) & (m_grid <= 100.0)
    sel_10 = (m_grid >= 1.0) & (m_grid <= 100.0)
    f_06_100 = float(np.sum(psi_f[sel_06] * wm[sel_06]))
    f_14_100 = float(np.sum(psi_f[sel_14] * wm[sel_14]))
    f_1_100 = float(np.sum(psi_f[sel_10] * wm[sel_10]))

    if f_PBH <= 1e-30:
        return {
            "m_mean_Msun": 0.0,
            "m_mode_ln_Msun": 0.0,
            "sigma_ln": 0.0,
            "m_peak_Msun": m_peak,
            "f_06_100": f_06_100,
            "f_14_100": f_14_100,
            "f_1_100": f_1_100,
        }
    psi = psi_f / f_PBH
    n_tot = float(np.sum((psi / m_grid) * wm))
    m_mean = 1.0 / n_tot if n_tot > 0.0 else 0.0
    lnm = np.log(m_grid)
    mu_ln = float(np.sum(lnm * psi * wm))
    var_ln = float(np.sum(((lnm - mu_ln) ** 2) * psi * wm))
    sigma_ln = float(np.sqrt(max(var_ln, 0.0)))
    return {
        "m_mean_Msun": float(m_mean),
        "m_mode_ln_Msun": float(np.exp(mu_ln)),
        "sigma_ln": sigma_ln,
        "m_peak_Msun": m_peak,
        "f_06_100": f_06_100,
        "f_14_100": f_14_100,
        "f_1_100": f_1_100,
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


def rate_chen_huang_mono(f_tilde, m_Msun):
    """Chen & Huang (2018) / Nitz & Wang (2022) Eq. (2) equal-mass merger rate [Gpc^-3 yr^-1]."""
    return 3.0e6 * (f_tilde**2) * (0.7 * f_tilde**2 + SIGMA_EQ_CH**2) ** (-21.0 / 74.0) * (m_Msun ** (-32.0 / 37.0))


def rate_hutsi_2body_mono(f_PBH, m_Msun):
    """Hutsi+21 / Andres-Carcasona+26 Eq. (A.1) monochromatic equal-mass 2-body rate [Gpc^-3 yr^-1]."""
    S1 = hutsi_S1(f_PBH, 2.0 * m_Msun, m_Msun, 1.0)
    S2 = hutsi_S2_z0(f_PBH)
    return 1.6e6 * (2.0 ** (36.0 / 37.0)) * (f_PBH ** (53.0 / 37.0)) * (m_Msun ** (-32.0 / 37.0)) * S1 * S2


def rate_vaskonen_3body_mono(f_PBH, m_Msun):
    """Andres-Carcasona+26 Eq. (A.2) / Raidal+24 monochromatic 3-body rate (gamma=1, K=4) [Gpc^-3 yr^-1]."""
    return 7.9e4 * (f_PBH ** (473.0 / 259.0)) * (m_Msun ** (-27.0 / 37.0)) * (36.0 / 19.0)


def _solve_lowest_root(fn, f_lo=1e-6, f_hi=1.0, n_scan=1200):
    fs = np.geomspace(f_lo, f_hi, n_scan)
    vals = np.array([fn(float(ff)) for ff in fs])
    for j in range(len(fs) - 1):
        if vals[j] * vals[j + 1] <= 0.0:
            return float(brentq(fn, float(fs[j]), float(fs[j + 1]), xtol=1e-10))
    return np.inf


class ConstraintSet:
    def __init__(self, bounds_dir=None):
        if bounds_dir is None:
            bounds_dir = os.path.join(os.path.dirname(__file__), "data", "bounds")
        self.curves = {}
        self._grid_cache = {}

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

        # Kacanja, Soni, Akyuz & Nitz (2026, arXiv:2602.12115): empirical O1-O4a subsolar rates
        # and published 90% CL effective-fraction curve f_tilde_PBH
        m_kac_ft, ft90_kac = _load("pbh_LIGO-subsolar-O1-O2-O3-O4a.txt", 1, 0.01)
        arr_rates = np.loadtxt(os.path.join(bounds_dir, "pbh_Kacanja-subsolar-O1-O4a-rates.txt"), comments="#")
        idx_r = np.argsort(arr_rates[:, 0])
        self.kac_Mc = arr_rates[idx_r, 0]
        self.kac_R90 = arr_rates[idx_r, 1]
        self.kac_R95 = self.kac_R90 * CL95_OVER_CL90
        self.kac_VT = LN10 / self.kac_R90  # empirical O1-O4a <VT(M_c)> [Gpc^3 yr]
        self.kac_M_eq = self.kac_Mc * (2.0 ** 0.2)  # equal-mass component mass

        # Monochromatic subsolar curves for all conversion variants (used for sensitivity checks)
        self.curves["Kacanja_90_raw"] = (m_kac_ft, ft90_kac)
        self.curves["Kacanja_95_pow"] = (m_kac_ft, ft90_kac * (CL95_OVER_CL90 ** (37.0 / 53.0)))

        ft95_ch = np.array([
            _solve_lowest_root(lambda f: rate_chen_huang_mono(f, float(self.kac_M_eq[i])) - float(self.kac_R95[i]))
            for i in range(len(self.kac_M_eq))
        ])
        f95_h21_23b = np.array([
            _solve_lowest_root(lambda f: rate_hutsi_2body_mono(f, float(self.kac_M_eq[i]))
                               + rate_vaskonen_3body_mono(f, float(self.kac_M_eq[i])) - float(self.kac_R95[i]))
            for i in range(len(self.kac_M_eq))
        ])
        f95_h21_2b = np.array([
            _solve_lowest_root(lambda f: rate_hutsi_2body_mono(f, float(self.kac_M_eq[i])) - float(self.kac_R95[i]))
            for i in range(len(self.kac_M_eq))
        ])
        f95_undo_S12 = np.array([
            _solve_lowest_root(lambda f: (hutsi_S1(f, 2.0 * float(self.kac_M_eq[i]), float(self.kac_M_eq[i]), 1.0)
                                          * hutsi_S2_z0(f)) ** (37.0 / 53.0) * f - float(ft95_ch[i]))
            for i in range(len(self.kac_M_eq))
        ])
        self.curves["Kacanja_95_ch"] = (self.kac_M_eq, ft95_ch)
        self.curves["Kacanja_95_h21_23b"] = (self.kac_M_eq, f95_h21_23b)
        fin_2b = np.isfinite(f95_h21_2b)
        self.curves["Kacanja_95_h21_2b"] = (self.kac_M_eq[fin_2b], f95_h21_2b[fin_2b])
        fin_s12 = np.isfinite(f95_undo_S12)
        self.curves["Kacanja_95_undo_S12"] = (self.kac_M_eq[fin_s12], f95_undo_S12[fin_s12])

        self.kac_conversion_summary = {
            "Mchirp_Msun": self.kac_Mc.tolist(),
            "M_pbh_eq_Msun": self.kac_M_eq.tolist(),
            "R90_Gpc3yr": self.kac_R90.tolist(),
            "R95_Gpc3yr": self.kac_R95.tolist(),
            "VT_Gpc3yr": self.kac_VT.tolist(),
            "ftilde_90_published": ft90_kac.tolist(),
            "ftilde_95_pow": (ft90_kac * (CL95_OVER_CL90 ** (37.0 / 53.0))).tolist(),
            "ftilde_95_ch": ft95_ch.tolist(),
            "f_95_h21_23b": f95_h21_23b.tolist(),
            "f_95_h21_2b": [float(x) if np.isfinite(x) else None for x in f95_h21_2b],
            "f_95_undo_S12": [float(x) if np.isfinite(x) else None for x in f95_undo_S12],
        }

        # Digitized LVK O1-O4a resolvable-binary bounds (arXiv:2605.15749v2 Figs. 1 & 2)
        self.o4a_astro = {}
        for s in (0.0, 0.6, 1.0, 1.5):
            m, f = _load(f"pbh_LVK-O4a-2605-astro-s{s:.1f}.txt", 1, 1.0)
            self.o4a_astro[s] = (np.log10(m), np.log10(np.maximum(f, 1e-30)))
            if s == 0.0:
                self.curves["LVK_O4a_2605_mono"] = (m, f)

        self.o4a_sml = {0.0: self.o4a_astro[0.0]}
        self.o4a_rs = {0.0: self.o4a_astro[0.0]}
        for s in (0.6, 1.0, 1.5):
            ms, fs = _load(f"pbh_LVK-O4a-2605-sml-s{s:.1f}.txt", 1, 1.0)
            self.o4a_sml[s] = (np.log10(ms), np.log10(np.maximum(fs, 1e-30)))
            mr, fr = _load(f"pbh_LVK-O4a-2605-rs-s{s:.1f}.txt", 1, 1.0)
            self.o4a_rs[s] = (np.log10(mr), np.log10(np.maximum(fr, 1e-30)))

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

    def _get_grid_weights(self, m_grid):
        key = (len(m_grid), float(m_grid[0]), float(m_grid[-1]))
        cached = self._grid_cache.get(key)
        if cached is not None:
            return cached
        wm = _trapz_lnm_weights(m_grid)
        inv_w = {}
        for name in self.curves:
            fm = self.f_max_at(name, m_grid)
            inv_w[name] = np.where(np.isfinite(fm), wm / fm, 0.0)
        fm_o4a = self.f_max_at("LVK_O4a_2605_mono", m_grid)
        in_06_100 = (m_grid >= 0.6) & (m_grid <= 100.0) & np.isfinite(fm_o4a)
        inv_w["LVK_O4a_2605_mono_06_100"] = np.where(in_06_100, wm / fm_o4a, 0.0)

        # Precompute Kacanja et al. (2026) pair-integrated subsolar <VT(M_c)> matrices
        # Search box: primary m_hi in [0.1, 2.0] Msun, secondary m_lo in [0.1, 1.0] Msun, Mc in [0.1, 1.2] Msun
        sel_kac = (m_grid >= 0.1) & (m_grid <= 2.0)
        ms_k = m_grid[sel_kac]
        m1 = ms_k[:, None]
        m2 = ms_k[None, :]
        M_k = m1 + m2
        eta_k = m1 * m2 / (M_k**2)
        Mc_k = M_k * (eta_k**0.6)
        in_box = (
            (np.maximum(m1, m2) <= 2.0)
            & (np.minimum(m1, m2) >= 0.1)
            & (np.minimum(m1, m2) <= 1.0)
            & (Mc_k >= self.kac_Mc[0])
            & (Mc_k <= self.kac_Mc[-1])
        )
        ln_vt = np.interp(
            np.log(np.clip(Mc_k, self.kac_Mc[0], self.kac_Mc[-1])),
            np.log(self.kac_Mc),
            np.log(self.kac_VT),
        )
        vt_k = np.where(in_box, np.exp(ln_vt), 0.0)
        ker2_geom = vt_k * 1.6e6 * (M_k ** (-32.0 / 37.0)) * (eta_k ** (-34.0 / 37.0))
        ker3_geom = vt_k * 7.9e4 * (36.0 / 19.0) * ((4.0 * eta_k) ** (-10.0 / 7.0))

        cached = {
            "wm": wm,
            "lnm": np.log(m_grid),
            "inv_m_wm": wm / m_grid,
            "m_wm": m_grid * wm,
            "inv_w": inv_w,
            "sel_5_100": (m_grid >= 5.0) & (m_grid <= 100.0),
            "sel_kac": sel_kac,
            "wm_kac": wm[sel_kac],
            "M_kac": M_k,
            "ker2_kac": ker2_geom,
            "ker3_kac": ker3_geom,
        }
        self._grid_cache[key] = cached
        return cached

    def emf_integral(self, name, m_grid, psi_f, weaken_factor=1.0):
        """Carr+17 extended-mass-function integral I = int [psi_f(m) / (w * f_max(m))] d ln m."""
        gc = self._get_grid_weights(m_grid)
        return float(np.dot(psi_f, gc["inv_w"][name])) / float(weaken_factor)

    def kacanja_pair_ndet(self, m_grid, psi_f, f_PBH, include_3body=True):
        """Expected O1-O4a detections N_det in Kacanja et al. (2026) subsolar search box.

        Integrates early 2-body (+ early 3-body, gamma=1, K=4, Fbar=1 conservative)
        merger rate with full Hutsi et al. (2021) suppression S = S_1(psi,f,M) * S_2(f)
        against empirical <VT(M_c)> = ln(10)/R_90(M_c) over m_hi in [0.1,2], m_lo in [0.1,1],
        M_c in [0.1, 1.2] M_sun. At 95% CL (null search): N_det <= -ln(0.05) = 2.9957.
        """
        if f_PBH <= 1e-12:
            return 0.0, 0.0
        gc = self._get_grid_weights(m_grid)
        sel = gc["sel_kac"]
        psi_k = psi_f[sel]
        if not np.any(psi_k > 1e-30):
            return 0.0, 0.0
        inv_f = 1.0 / f_PBH
        n_tot = float(np.dot(psi_f, gc["inv_m_wm"])) * inv_f
        if n_tot <= 0.0:
            return 0.0, 0.0
        m_mean = 1.0 / n_tot
        m2_mean = float(np.dot(psi_f, gc["m_wm"])) * inv_f / n_tot
        m2_over_m1sq = m2_mean / (m_mean**2)
        S2 = hutsi_S2_z0(f_PBH)
        M_k = gc["M_kac"]
        S1 = hutsi_S1_vec(f_PBH, M_k, m_mean, m2_over_m1sq)
        wp = (psi_k * inv_f) * gc["wm_kac"]
        N2 = float((f_PBH ** (53.0 / 37.0)) * S2 * (wp @ (gc["ker2_kac"] * S1) @ wp))
        if not include_3body:
            return N2, 0.0
        exp_M = 179.0 / 259.0 - 2122.0 / 333.0
        N3 = float(
            (f_PBH ** (473.0 / 259.0))
            * (m_mean ** (-27.0 / 37.0))
            * (wp @ (gc["ker3_kac"] * ((M_k / (2.0 * m_mean)) ** exp_M)) @ wp)
        )
        return N2, N3

    def subsolar_ratio(self, m_grid, psi_f, f_PBH, subsolar_mode="kacanja_95_pair"):
        """Evaluate Kacanja et al. (2026, arXiv:2602.12115) subsolar bound ratio (<= 1 allowed).

        Modes:
          - 'kacanja_95_pair'    : 95% CL exact pair-integrated N_det(2+3-body, Hutsi S1*S2) / ln(20) [primary]
          - 'kacanja_95_pair_2b' : 95% CL pair-integrated N_det(2-body only, Hutsi S1*S2) / ln(20)
          - 'kacanja_95_h21_23b' : 95% CL Carr+17 EMF of R2+R3=R95 monochromatic inversion
          - 'kacanja_95_h21_2b'  : 95% CL Carr+17 EMF of R2=R95 monochromatic inversion (2-body only)
          - 'kacanja_95_undo_S12': 95% CL Carr+17 EMF of literal f_tilde_95 = (S1*S2)^(37/53) f inversion
          - 'kacanja_95_ch'      : 95% CL Carr+17 EMF of exact Chen-Huang R95 unsuppressed f_tilde
          - 'kacanja_95_pow'     : 95% CL Carr+17 EMF of power-law (ln20/ln10)^(37/53) unsuppressed f_tilde
          - 'kacanja_90_raw'     : Legacy uncorrected 90% CL unsuppressed f_tilde (audit baseline only)
          - 'none'               : Disabled (0.0; rely solely on arXiv:2605.15749 for O1-O4a)
        """
        if subsolar_mode == "none" or f_PBH <= 1e-30:
            return 0.0
        if subsolar_mode == "kacanja_95_pair":
            N2, N3 = self.kacanja_pair_ndet(m_grid, psi_f, f_PBH, include_3body=True)
            return (N2 + N3) / LN20
        if subsolar_mode == "kacanja_95_pair_2b":
            N2, _ = self.kacanja_pair_ndet(m_grid, psi_f, f_PBH, include_3body=False)
            return N2 / LN20
        curve_map = {
            "kacanja_95_h21_23b": "Kacanja_95_h21_23b",
            "kacanja_95_h21_2b": "Kacanja_95_h21_2b",
            "kacanja_95_undo_S12": "Kacanja_95_undo_S12",
            "kacanja_95_ch": "Kacanja_95_ch",
            "kacanja_95_pow": "Kacanja_95_pow",
            "kacanja_90_raw": "Kacanja_90_raw",
        }
        if subsolar_mode not in curve_map:
            raise ValueError(f"Unknown subsolar_mode: {subsolar_mode}")
        gc = self._get_grid_weights(m_grid)
        return float(np.dot(psi_f, gc["inv_w"][curve_map[subsolar_mode]]))

    @staticmethod
    def _interp_o4a_table(lm_val, table_dict, sigma_ln):
        sigs = (0.0, 0.6, 1.0, 1.5)
        sc = float(np.clip(sigma_ln, sigs[0], sigs[-1]))
        for i in range(len(sigs) - 1):
            s0, s1 = sigs[i], sigs[i + 1]
            if s0 <= sc <= s1:
                t = (sc - s0) / (s1 - s0)
                lm0, lf0 = table_dict[s0]
                lm1, lf1 = table_dict[s1]
                if lm_val < lm0[0] or lm_val > lm0[-1] or lm_val < lm1[0] or lm_val > lm1[-1]:
                    return np.inf
                v0 = float(np.interp(lm_val, lm0, lf0))
                v1 = float(np.interp(lm_val, lm1, lf1))
                return float(10.0 ** ((1.0 - t) * v0 + t * v1))
        return np.inf

    def o4a_2605_fmax(self, m_mean, sigma_ln, mode="agnostic_env", m_range=None):
        """95% CL upper limit f_max(<m>, sigma) from arXiv:2605.15749v2 Figs. 1 & 2."""
        if mode == "none" or m_mean <= 0.0:
            return np.inf
        if mode.endswith("_06_100"):
            m_range = (0.6, 100.0)
            mode = mode[: -len("_06_100")]
        if m_range is not None and (m_mean < m_range[0] or m_mean > m_range[1]):
            return np.inf
        lm = float(np.log10(m_mean))
        if mode == "astro":
            return self._interp_o4a_table(lm, self.o4a_astro, sigma_ln)
        if mode == "sml":
            return self._interp_o4a_table(lm, self.o4a_sml, sigma_ln)
        if mode == "rs":
            return self._interp_o4a_table(lm, self.o4a_rs, sigma_ln)
        if mode == "agnostic_env":
            va = self._interp_o4a_table(lm, self.o4a_astro, sigma_ln)
            vs = self._interp_o4a_table(lm, self.o4a_sml, sigma_ln)
            if np.isfinite(va) and np.isfinite(vs):
                return max(va, vs)
            return va
        if mode == "agnostic_rs_env":
            va = self._interp_o4a_table(lm, self.o4a_astro, sigma_ln)
            vr = self._interp_o4a_table(lm, self.o4a_rs, sigma_ln)
            if np.isfinite(va) and np.isfinite(vr):
                return max(va, vr)
            return va
        raise ValueError(f"Unknown O4a mode: {mode}")

    def o4a_2605_emf_06_100(self, m_grid, psi_f):
        """Diagnostic Carr+17 monochromatic EMF integral of arXiv:2605.15749 Fig. 1 over [0.6, 100] M_sun."""
        gc = self._get_grid_weights(m_grid)
        return float(np.dot(psi_f, gc["inv_w"]["LVK_O4a_2605_mono_06_100"]))

    def fast_max_ratio(self, m_grid, psi_f, f_PBH, ogle_mode="relaxed",
                       ohc_weaken=1.0, o20_weaken=1.0, o4a_mode="agnostic_env",
                       subsolar_mode="kacanja_95_pair", ml_rule="per",
                       include_gw=True, include_rbbh=True):
        """Fast evaluation of max constraint ratio (<= 1 allowed), consistent with eval_all()."""
        gc = self._get_grid_weights(m_grid)
        iw = gc["inv_w"]
        ogle_key = {
            "strict": "OGLE20_strict",
            "cautun": "OGLE20_cautun",
            "relaxed": "OGLE20_relaxed",
        }[ogle_mode]

        I_hsc = float(np.dot(psi_f, iw["HSC"]))
        I_ohc = float(np.dot(psi_f, iw["OGLE_HC"])) / float(ohc_weaken)
        I_eros = float(np.dot(psi_f, iw["EROS"]))
        I_o20 = float(np.dot(psi_f, iw[ogle_key])) / float(o20_weaken)
        ml_val = (I_hsc + I_ohc + I_eros + I_o20) if ml_rule == "sum" else max(I_hsc, I_ohc, I_eros, I_o20)
        mx = max(float(f_PBH), ml_val)

        if not include_gw:
            return mx

        I_lp = float(np.dot(psi_f, iw["LIGO_perturbed"]))
        if I_lp > mx:
            mx = I_lp

        R_sub = self.subsolar_ratio(m_grid, psi_f, f_PBH, subsolar_mode=subsolar_mode)
        if R_sub > mx:
            mx = R_sub

        if o4a_mode != "none" and f_PBH > 1e-30:
            if o4a_mode == "emf_06_100":
                r_o4a = float(np.dot(psi_f, iw["LVK_O4a_2605_mono_06_100"]))
            else:
                inv_f = 1.0 / f_PBH
                n_tot = float(np.dot(psi_f, gc["inv_m_wm"])) * inv_f
                m_mean = 1.0 / n_tot if n_tot > 0.0 else 0.0
                mu_ln = float(np.dot(psi_f, gc["lnm"] * gc["wm"])) * inv_f
                diff = gc["lnm"] - mu_ln
                sig_ln = float(np.sqrt(max(float(np.dot(psi_f, (diff * diff) * gc["wm"])) * inv_f, 0.0)))
                fmax_o4a = self.o4a_2605_fmax(m_mean, sig_ln, mode=o4a_mode)
                r_o4a = float(f_PBH) / fmax_o4a if np.isfinite(fmax_o4a) else 0.0
            if r_o4a > mx:
                mx = r_o4a

        if include_rbbh and f_PBH > 1e-6:
            sel5 = gc["sel_5_100"]
            f_5_100 = float(np.dot(psi_f[sel5], gc["wm"][sel5]))
            if f_5_100 > 1e-5:
                R_bbh = early_binary_merger_rate(m_grid, psi_f, f_PBH, m_lo=5.0, m_hi=100.0, n_sub=40)
                if R_bbh / 50.0 > mx:
                    mx = R_bbh / 50.0
        return mx

    def eval_all(self, m_grid, psi_f, f_PBH, ogle_mode="relaxed",
                 ohc_weaken=1.0, o20_weaken=1.0, o4a_mode="agnostic_env",
                 subsolar_mode="kacanja_95_pair", ml_rule="per",
                 include_o4a_box=True):
        """Evaluate all constraints for a given mass function psi_f = df_PBH/dln m.

        Returns dict of Carr+17 integrals I_i (<= 1 allowed), Kacanja et al. (2026)
        95% CL subsolar ratio R_Kacanja_subO4a (<= 1 allowed), arXiv:2605.15749
        O4a ratio R_O4a_2605 = f_PBH / f_max(<m>, sigma) (<= 1 allowed), direct
        early-binary merger rate R_LVK [Gpc^-3 yr^-1], mass-function moments,
        and pass/fail flags.
        """
        ogle_key = {
            "strict": "OGLE20_strict",
            "cautun": "OGLE20_cautun",
            "relaxed": "OGLE20_relaxed",
        }[ogle_mode]

        I_hsc = self.emf_integral("HSC", m_grid, psi_f)
        I_ohc = self.emf_integral("OGLE_HC", m_grid, psi_f, weaken_factor=ohc_weaken)
        I_eros = self.emf_integral("EROS", m_grid, psi_f)
        I_o20 = self.emf_integral(ogle_key, m_grid, psi_f, weaken_factor=o20_weaken)
        I_ligo_p = self.emf_integral("LIGO_perturbed", m_grid, psi_f)

        # Kacanja et al. (2026, arXiv:2602.12115): active mode + pair-integrated diagnostics
        R_sub = self.subsolar_ratio(m_grid, psi_f, f_PBH, subsolar_mode=subsolar_mode)
        N2_kac, N3_kac = self.kacanja_pair_ndet(m_grid, psi_f, f_PBH, include_3body=True)
        R_sub_pair_2b = N2_kac / LN20
        R_sub_pair_23b = (N2_kac + N3_kac) / LN20
        I_sub_h21_23b = self.emf_integral("Kacanja_95_h21_23b", m_grid, psi_f)
        I_sub_95_ch = self.emf_integral("Kacanja_95_ch", m_grid, psi_f)
        I_sub_90_raw = self.emf_integral("Kacanja_90_raw", m_grid, psi_f)

        # Conservative halo/clustering sensitivity envelopes informed by Morales-Zapien et al. (2026, arXiv:2610.30510)
        I_ohc_cons = self.emf_integral("OGLE_HC", m_grid, psi_f, weaken_factor=3.44)
        I_ohc_stress = self.emf_integral("OGLE_HC", m_grid, psi_f, weaken_factor=6.03)
        I_o20_cons = self.emf_integral("OGLE20_relaxed", m_grid, psi_f, weaken_factor=1.16)

        mom = mass_function_moments(m_grid, psi_f, f_PBH)
        I_o4a_emf = self.o4a_2605_emf_06_100(m_grid, psi_f)
        if o4a_mode == "none":
            fmax_o4a = np.inf
            r_o4a = 0.0
        elif o4a_mode == "emf_06_100":
            fmax_o4a = np.nan
            r_o4a = I_o4a_emf
        else:
            fmax_o4a = self.o4a_2605_fmax(mom["m_mean_Msun"], mom["sigma_ln"], mode=o4a_mode)
            r_o4a = float(f_PBH) / fmax_o4a if np.isfinite(fmax_o4a) else 0.0

        fmax_o4a_astro = self.o4a_2605_fmax(mom["m_mean_Msun"], mom["sigma_ln"], mode="astro")
        fmax_o4a_sml = self.o4a_2605_fmax(mom["m_mean_Msun"], mom["sigma_ln"], mode="sml")
        r_o4a_astro = float(f_PBH) / fmax_o4a_astro if np.isfinite(fmax_o4a_astro) else 0.0
        r_o4a_sml = float(f_PBH) / fmax_o4a_sml if np.isfinite(fmax_o4a_sml) else 0.0

        R_lvk_band = early_binary_merger_rate(m_grid, psi_f, f_PBH, m_lo=5.0, m_hi=100.0)

        ml_max = max(I_hsc, I_ohc, I_eros, I_o20)
        ml_sum = I_hsc + I_ohc + I_eros + I_o20
        gw_max_no_o4a = max(I_ligo_p, R_sub)
        gw_max = max(gw_max_no_o4a, r_o4a)

        pass_dm = f_PBH <= 1.0
        pass_ml_per = ml_max <= 1.0
        pass_ml_sum = ml_sum <= 1.0
        pass_ml = pass_ml_sum if ml_rule == "sum" else pass_ml_per
        pass_rbbh = (R_lvk_band <= 50.0) if include_o4a_box else True
        pass_gw_no_o4a = (gw_max_no_o4a <= 1.0) and pass_rbbh
        pass_gw = (gw_max <= 1.0) and pass_rbbh
        pass_all_no_o4a = pass_dm and pass_ml and pass_gw_no_o4a
        pass_all = pass_dm and pass_ml and pass_gw

        return {
            "f_PBH": float(f_PBH),
            **mom,
            "I_HSC": I_hsc,
            "I_OGLE_HC": I_ohc,
            "I_OGLE_HC_cons34": I_ohc_cons,
            "I_OGLE_HC_stress60": I_ohc_stress,
            "I_EROS": I_eros,
            "I_OGLE20": I_o20,
            "I_OGLE20_cons12": I_o20_cons,
            "I_LIGO_pert": I_ligo_p,
            "R_Kacanja_subO4a": float(R_sub),
            "N_det_Kacanja_2b": float(N2_kac),
            "N_det_Kacanja_3b": float(N3_kac),
            "R_Kacanja_pair_2b": float(R_sub_pair_2b),
            "R_Kacanja_pair_23b": float(R_sub_pair_23b),
            "I_Kacanja_95_h21_23b": float(I_sub_h21_23b),
            "I_Kacanja_95_ch": float(I_sub_95_ch),
            "I_Kacanja_90_raw": float(I_sub_90_raw),
            "f_max_O4a_2605": float(fmax_o4a) if np.isfinite(fmax_o4a) else None,
            "R_O4a_2605": float(r_o4a),
            "R_O4a_2605_astro": float(r_o4a_astro),
            "R_O4a_2605_sml": float(r_o4a_sml),
            "I_O4a_2605_emf_06_100": float(I_o4a_emf),
            "R_BBH_5_100_Gpc3yr": R_lvk_band,
            "ML_max": ml_max,
            "ML_sum": ml_sum,
            "GW_max_no_o4a": gw_max_no_o4a,
            "GW_max": gw_max,
            "pass_DM": pass_dm,
            "pass_ML_per": pass_ml_per,
            "pass_ML_sum": pass_ml_sum,
            "pass_GW_no_o4a": pass_gw_no_o4a,
            "pass_GW": pass_gw,
            "pass_all_no_o4a": pass_all_no_o4a,
            "pass_all": pass_all,
        }


def early_binary_merger_rate(m_grid, psi_f, f_PBH, m_lo=5.0, m_hi=100.0, n_sub=40):
    """Direct z=0 early two-body PBH merger rate in [m_lo, m_hi] [Gpc^-3 yr^-1].

    Uses Andres-Carcasona et al. (2026, arXiv:2605.15749) Eq. (A.1) with Hutsi et al. (2021)
    suppression S = S_1 * S_2(z=0). Note psi(m) = psi_f(m) / f_PBH so int psi d ln m = 1.
    """
    if f_PBH < 1e-12:
        return 0.0
    wm = _trapz_lnm_weights(m_grid)
    psi = psi_f / f_PBH
    n_tot = float(np.sum((psi / m_grid) * wm))
    if n_tot <= 0.0:
        return 0.0
    m_mean = 1.0 / n_tot
    m2_mean = float(np.sum((m_grid * psi) * wm)) / n_tot
    m2_over_m1sq = m2_mean / (m_mean**2)
    S2 = hutsi_S2_z0(f_PBH)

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
    ker = 1.6e6 * (f_PBH ** (53.0 / 37.0)) * (M ** (-32.0 / 37.0)) * (eta ** (-34.0 / 37.0)) * S1 * S2
    return float(np.sum(ker * (ps * ws)[:, None] * (ps * ws)[None, :]))
