"""QCD-aware critical-collapse PBH abundance and extended mass function.

Implements Gaussian nonlinear compaction-function threshold statistics
following Franciolini, Iovino, Vaskonen & Veermae (2023, arXiv:2306.17149),
Musco, De Luca, Franciolini & Riotto (2021, arXiv:2011.03014), Escriva,
Germani & Sheth (2020, arXiv:1907.13311), Young (2019, arXiv:1905.01230),
and Franciolini, Musco, Pani & Urbano (2022, arXiv:2209.05959).

For purely Gaussian curvature perturbations zeta = zeta_G, the linear
compaction satisfies C_1 = C_G and C = C_1 - C_1^2 / (4 Phi), so zeta_G
integrates out analytically to a 1D Gaussian P_G(C_1).
"""
import numpy as np
from scipy.special import gammaincc, gamma as gamma_fn
from scipy.optimize import brentq
from qcd_background import QCDBackground, OMEGA_DM


def W_tophat(x):
    """Real-space top-hat window function 3(sin x - x cos x)/x^3."""
    x = np.asarray(x, dtype=float)
    small = np.abs(x) < 1e-2
    xs = np.where(small, 1.0, x)
    val = 3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3
    taylor = 1.0 - x**2 / 10.0 + x**4 / 280.0 - x**6 / 15120.0
    return np.where(small, taylor, val)


def W_gaussian(x):
    """Gaussian window function exp(-x^2 / 2)."""
    x = np.asarray(x, dtype=float)
    return np.exp(-0.5 * x**2)


def T_rad(x):
    """Linear radiation transfer function T(k, r_H) = 3(sin y - y cos y)/y^3, y = x/sqrt(3)."""
    return W_tophat(np.asarray(x, dtype=float) / np.sqrt(3.0))


def _gamma_inc_diff(a, x):
    """Gamma(a) - Gamma(a, x) = lower incomplete gamma gamma(a, x)."""
    # gammainc(a, x) = gamma(a, x)/Gamma(a)
    from scipy.special import gammainc
    return gammainc(a, x) * gamma_fn(a)


def _F_alpha(alpha_s):
    a = 2.5 / alpha_s
    g_lo = _gamma_inc_diff(a, 1.0 / alpha_s)
    ratio = (2.0 / 5.0) * np.exp(-1.0 / alpha_s) * alpha_s ** (1.0 - a) / g_lo
    return np.sqrt(np.maximum(1.0 - ratio, 1e-15))


def delta_th_EGS(alpha_s):
    """Escriva, Germani & Sheth (2020) analytic threshold C_th(alpha_s) [2306.17149 Eq. S6]."""
    a = 2.5 / alpha_s
    g_lo = _gamma_inc_diff(a, 1.0 / alpha_s)
    return (4.0 / 15.0) * np.exp(-1.0 / alpha_s) * alpha_s ** (1.0 - a) / g_lo


_RM_ALPHA_CACHE = {}


def solve_rm_and_alpha(kstar, delta, use_transfer=True):
    """Solve 2306.17149 Eqs. (S4)-(S5) for peak compaction radius r_m and shape alpha_s.

    Returns (kstar * r_m, alpha_s, delta_th_RD). Note the result depends only on
    (delta, use_transfer) for a scale-invariant dimensionless log-normal shape.
    """
    cache_key = (round(float(delta), 10), bool(use_transfer))
    if cache_key in _RM_ALPHA_CACHE:
        return _RM_ALPHA_CACHE[cache_key]
    lnk_rel = np.linspace(-8.0 * delta, 8.0 * delta, 1601)
    dlnk = lnk_rel[1] - lnk_rel[0]
    k_rel = np.exp(lnk_rel)
    pz_norm = np.exp(-0.5 * (lnk_rel / delta) ** 2) / (np.sqrt(2.0 * np.pi) * delta)

    def eq_s4(x_star):
        # x = k * r_m = k_rel * x_star
        x = k_rel * x_star
        tr2 = T_rad(x) ** 2 if use_transfer else 1.0
        # [(x^2 - 1) sin(x)/x + cos(x)]
        small = x < 1e-2
        xs = np.where(small, 1.0, x)
        br = np.where(small, (2.0 / 3.0) * x**2 - (2.0 / 15.0) * x**4,
                      (x**2 - 1.0) * np.sin(xs) / xs + np.cos(xs))
        return np.sum(br * tr2 * pz_norm) * dlnk

    # Scan on log-spaced x_star in [0.1, 60.0] to capture broad-spectrum roots (Delta >= 1.5)
    xs_scan = np.geomspace(0.1, 60.0, 1500)
    vals = np.array([eq_s4(xx) for xx in xs_scan])
    root = None
    for i in range(len(xs_scan) - 1):
        if vals[i] > 0.0 and vals[i + 1] <= 0.0:
            root = brentq(eq_s4, xs_scan[i], xs_scan[i + 1], xtol=1e-9)
            break
    if root is None:
        root = 2.744
    x = k_rel * root
    tr2 = T_rad(x) ** 2 if use_transfer else 1.0
    # Eq. (S5): note int dk k cos(k r_m) P = int dlnk k^2 cos(x) P, int dk sin(k r_m) P = int dlnk k sin(x) P
    num = np.sum((k_rel**2) * np.cos(x) * tr2 * pz_norm) * dlnk
    den = np.sum(k_rel * np.sin(x) * tr2 * pz_norm) * dlnk
    rhs = -0.5 * (1.0 + root * num / den)
    # Note: for ultra-broad spectra (Delta >= 1.5), rhs approaches the broad-spectrum limit ~0.06-0.2
    # (alpha_s ~ 0.15-0.6, delta_th ~ 0.41-0.46) per Musco+21 / Escriva+20.
    def eq_s5(alpha_s):
        F = _F_alpha(alpha_s)
        return F * (1.0 + F) * alpha_s - rhs

    a_grid = np.geomspace(0.08, 30.0, 400)
    ev = np.array([eq_s5(aa) for aa in a_grid])
    alpha_s = None
    for i in range(len(a_grid) - 1):
        if ev[i] * ev[i + 1] <= 0.0:
            alpha_s = brentq(eq_s5, a_grid[i], a_grid[i + 1], xtol=1e-8)
            break
    if alpha_s is None:
        if rhs <= ev[0]:
            alpha_s = 0.08
        else:
            alpha_s = 30.0
    # Note: EGS Eq. (S6) gives threshold in compaction C_th; valid range ~[0.40, 0.67]
    dth = float(delta_th_EGS(alpha_s))
    res = (float(root), float(alpha_s), dth)
    _RM_ALPHA_CACHE[cache_key] = res
    return res


def qcd_delta_c_ratio(M_H_Msun, w, Phi, mode="fmpu22"):
    """Ratio delta_c^{QCD}(M_H) / delta_c^{RD} across the QCD crossover.

    Modes:
      - 'rd': 1.0 (pure radiation domination)
      - 'fmpu22': Smooth QCD dip calibrated to Franciolini, Musco, Pani & Urbano
        (2022, arXiv:2209.05959 Fig. 1): minimum delta_c/delta_c_RD = 0.50/0.55
        = 0.909 at M_H ~ 3 M_sun, smoothly approaching 1 outside the QCD epoch.
        The shape tracks the departure of w(M_H) and Phi(M_H) from RD values
        (1/3 and 2/3), matching the physical statement in Sec. II.3 of 2209.05959.
      - 'hyk13': Harada, Yoo & Kohri (2013) analytic EoS formula
        delta_c(w) = [3(1+w)/(5+3w)] * sin^2(pi*sqrt(w)/(1+3w)), normalized to w=1/3.
    """
    M = np.asarray(M_H_Msun, dtype=float)
    w = np.asarray(w, dtype=float)
    Phi = np.asarray(Phi, dtype=float)
    if mode == "rd":
        return np.ones_like(M)
    if mode == "hyk13":
        hyk = (3.0 * (1.0 + w) / (5.0 + 3.0 * w)) * np.sin(np.pi * np.sqrt(np.maximum(w, 1e-6)) / (1.0 + 3.0 * w)) ** 2
        hyk_rd = (3.0 * (4.0 / 3.0) / 6.0) * np.sin(np.pi * np.sqrt(1.0 / 3.0) / 2.0) ** 2
        return hyk / hyk_rd
    if mode == "fmpu22":
        # Weighted combination of EoS dip (1/3 - w) and Phi dip (2/3 - Phi)
        # normalized so the minimum matches 0.50/0.55 = 0.9091 (9.09% reduction)
        # and peaks at M_H ~ 2-3 M_sun as reported in 2209.05959 Sec. II.3.
        dw = np.maximum(1.0 / 3.0 - w, 0.0)
        dphi = np.maximum(2.0 / 3.0 - Phi, 0.0)
        raw = 0.75 * (dw / max(float(dw.max()), 1e-12)) + 0.25 * (dphi / max(float(dphi.max()), 1e-12))
        peak = max(float(raw.max()), 1e-12)
        return 1.0 - (1.0 - 0.50 / 0.55) * (raw / peak)
    raise ValueError(f"Unknown QCD threshold mode: {mode}")


def qcd_K_gamma(M_H_Msun, w, mode="rd"):
    """Critical-collapse prefactor K and exponent gamma(M_H).

    Pure RD: K=4.0, gamma=0.36 (or K=3.3 per 2603.05191 / 2011.03014 sensitivity check).
    QCD: tracks softening of EoS (mild reduction in gamma and variation in K around ~1 M_sun),
    used here as a controlled sensitivity check against fixed RD (K, gamma).
    """
    M = np.asarray(M_H_Msun, dtype=float)
    w = np.asarray(w, dtype=float)
    if mode == "rd":
        return np.full_like(M, 4.0), np.full_like(M, 0.36)
    if mode == "rd_k33":
        return np.full_like(M, 3.3), np.full_like(M, 0.36)
    if mode == "qcd_soft":
        # Mild modulation matching Musco et al. (2023) qualitative softening around 1-3 M_sun
        dw = np.clip((1.0 / 3.0 - w) / (1.0 / 3.0 - 0.23), 0.0, 1.0)
        gamma = 0.36 - 0.05 * dw
        K = 4.0 * (1.0 + 0.2 * dw)
        return K, gamma
    raise ValueError(mode)


class PBHAbundanceModel:
    """Computes sigma_c(M_H), beta(M_H), and f_PBH(m) = df_PBH/dln(m) for LN spectra."""

    def __init__(self, bg: QCDBackground, n_MH=180, n_m=220, n_k=401,
                 MH_min=1e-6, MH_max=1e4, m_min=1e-7, m_max=1e4):
        self.bg = bg
        self.MH_grid = np.geomspace(MH_min, MH_max, n_MH)
        self.lnMH = np.log(self.MH_grid)
        self.dlnMH = self.lnMH[1] - self.lnMH[0]
        self.m_grid = np.geomspace(m_min, m_max, n_m)
        self.lnm = np.log(self.m_grid)
        self.dlnm = self.lnm[1] - self.lnm[0]
        self.n_k = n_k

        # Thermal quantities on MH_grid
        th = bg.at_horizon_mass(self.MH_grid)
        self.k_H = th["k_Mpc_inv"]
        self.T_H = th["T_GeV"]
        self.w_H = th["w"]
        self.Phi_H = th["Phi"]
        self.gr_H = th["g_rho"]
        self.gs_H = th["g_s"]

        # Prefactor in 2306.17149 Eq. (14)
        self.pref_MH = (
            (1.0 / OMEGA_DM)
            * (self.MH_grid) ** (-0.5)
            * (self.gr_H / 106.75) ** 0.75
            * (self.gs_H / 106.75) ** (-1.0)
            / 7.9e-10
        )

    def sigma_c_unitA(self, kstar, delta, window="tophat", use_transfer=True, use_qcd_phi=True):
        """Compute sigma_c(M_H) / sqrt(A) on self.MH_grid [2306.17149 Eq. 18a].

        Here r_m = 1 / k_H is the horizon-crossing smoothing radius (k_H = aH),
        matching 2306.17149 / 2303.07980.
        """
        lnk = np.linspace(np.log(kstar) - 8.0 * delta, np.log(kstar) + 8.0 * delta, self.n_k)
        dlnk = lnk[1] - lnk[0]
        k = np.exp(lnk)
        pz_unit = np.exp(-0.5 * ((lnk - np.log(kstar)) / delta) ** 2) / (np.sqrt(2.0 * np.pi) * delta)

        # x = k * r_m = k / k_H, shape (n_MH, n_k)
        x = k[None, :] / self.k_H[:, None]
        W = W_tophat(x) if window == "tophat" else W_gaussian(x)
        T = T_rad(x) if use_transfer else 1.0
        Phi = self.Phi_H[:, None] if use_qcd_phi else (2.0 / 3.0)
        integrand = (4.0 / 9.0) * (Phi**2) * (x**4) * (W**2) * (T**2) * pz_unit[None, :]
        var = np.sum(integrand, axis=1) * dlnk
        return np.sqrt(np.maximum(var, 0.0))

    def compute_mass_function(self, A, kstar, delta, prescription="TH_NL_QCD",
                              cached_sigma_unit=None, cached_dth_rd=None):
        """Return dict with f_PBH (total), psi_f (df_PBH/dln m on m_grid), beta_MH, delta_c_MH.

        Prescriptions:
          - 'TH_NL_QCD'     : Top-hat + NL C(C_1) + EGS shape delta_th + QCD(Phi, d_c fmpu22, g*) [fiducial]
          - 'TH_NL_RD'      : Top-hat + NL C(C_1) + EGS shape delta_th + pure RD (Phi=2/3, const d_c)
          - 'TH_LIN_QCD'    : Top-hat + linear C=C_1 + EGS shape delta_th + QCD(Phi, d_c fmpu22, g*)
          - 'TH_NL_QCD_045' : Top-hat + NL + fixed base delta_c_RD=0.45 + QCD fmpu22
          - 'TH_NL_QCD_055' : Top-hat + NL + fixed base delta_c_RD=0.55 + QCD fmpu22
          - 'TH_NL_QCD_HYK' : Top-hat + NL + EGS shape delta_th + QCD HYK13 analytic EoS
          - 'TH_NL_QCD_noT' : Top-hat + NL + EGS shape delta_th + QCD fmpu22, no transfer T(k,r_m)
          - 'TH_NL_QCD_K33' : Same as fiducial but K=3.3 (matches 2603.05191)
          - 'TH_NL_QCD_soft': Same as fiducial but QCD-softened (K, gamma)
          - 'G_NL_QCD'      : Gaussian window + consistent delta_c_G=0.18 (Young 1905.01230 Table 1) + NL + QCD
          - 'G_LIN_QCD'     : Gaussian window + delta_c_G=0.18 + linear C=C_1 + QCD
        """
        cfg = {
            "TH_NL_QCD":      dict(win="tophat", nl=True,  qcd="fmpu22", qphi=True,  T=True,  dmode="egs",  kg="rd"),
            "TH_NL_RD":       dict(win="tophat", nl=True,  qcd="rd",     qphi=False, T=True,  dmode="egs",  kg="rd"),
            "TH_LIN_QCD":     dict(win="tophat", nl=False, qcd="fmpu22", qphi=True,  T=True,  dmode="egs",  kg="rd"),
            "TH_NL_QCD_045":  dict(win="tophat", nl=True,  qcd="fmpu22", qphi=True,  T=True,  dmode=0.45,   kg="rd"),
            "TH_NL_QCD_055":  dict(win="tophat", nl=True,  qcd="fmpu22", qphi=True,  T=True,  dmode=0.55,   kg="rd"),
            "TH_NL_QCD_HYK":  dict(win="tophat", nl=True,  qcd="hyk13",  qphi=True,  T=True,  dmode="egs",  kg="rd"),
            "TH_NL_QCD_noT":  dict(win="tophat", nl=True,  qcd="fmpu22", qphi=True,  T=False, dmode="egs",  kg="rd"),
            "TH_NL_QCD_K33":  dict(win="tophat", nl=True,  qcd="fmpu22", qphi=True,  T=True,  dmode="egs",  kg="rd_k33"),
            "TH_NL_QCD_soft": dict(win="tophat", nl=True,  qcd="fmpu22", qphi=True,  T=True,  dmode="egs",  kg="qcd_soft"),
            "G_NL_QCD":       dict(win="gauss",  nl=True,  qcd="fmpu22", qphi=True,  T=True,  dmode=0.18,   kg="rd"),
            "G_LIN_QCD":      dict(win="gauss",  nl=False, qcd="fmpu22", qphi=True,  T=True,  dmode=0.18,   kg="rd"),
        }[prescription]

        if cached_sigma_unit is not None:
            sig_c = np.sqrt(A) * cached_sigma_unit
        else:
            sig_c = np.sqrt(A) * self.sigma_c_unitA(kstar, delta, window=cfg["win"],
                                                    use_transfer=cfg["T"], use_qcd_phi=cfg["qphi"])

        if cfg["dmode"] == "egs":
            if cached_dth_rd is not None:
                dth_rd = cached_dth_rd
            else:
                _, _, dth_rd = solve_rm_and_alpha(kstar, delta, use_transfer=cfg["T"])
        else:
            dth_rd = float(cfg["dmode"])

        ratio = qcd_delta_c_ratio(self.MH_grid, self.w_H, self.Phi_H, mode=cfg["qcd"])
        dth_MH = dth_rd * ratio
        K_MH, gam_MH = qcd_K_gamma(self.MH_grid, self.w_H, mode=cfg["kg"])
        Phi_MH = self.Phi_H if cfg["qphi"] else np.full_like(self.MH_grid, 2.0 / 3.0)

        # Evaluate d beta / d ln m on (n_m, n_MH)
        # mu = (m / (K * M_H))^(1/gamma)
        ln_ratio = self.lnm[:, None] - (np.log(K_MH) + self.lnMH)[None, :]
        # Clip exponent to avoid overflow
        ln_mu = ln_ratio / gam_MH[None, :]
        valid_mu = ln_mu < 10.0
        mu = np.where(valid_mu, np.exp(np.minimum(ln_mu, 10.0)), np.inf)
        C_val = dth_MH[None, :] + mu
        sig = np.maximum(sig_c[None, :], 1e-30)

        if cfg["nl"]:
            Phi_2d = Phi_MH[None, :]
            mask = valid_mu & (C_val < Phi_2d)
            disc = np.where(mask, np.maximum(1.0 - C_val / Phi_2d, 1e-30), 1.0)
            C1 = np.where(mask, 2.0 * Phi_2d * (1.0 - np.sqrt(disc)), 0.0)
            jac = np.where(mask, 1.0 / np.sqrt(disc), 0.0)
        else:
            mask = valid_mu
            C1 = np.where(mask, C_val, 0.0)
            jac = np.where(mask, 1.0, 0.0)

        arg = -0.5 * (C1 / sig) ** 2
        P_G = np.where(mask & (arg > -700.0),
                       np.exp(np.maximum(arg, -700.0)) / (np.sqrt(2.0 * np.pi) * sig),
                       0.0)
        with np.errstate(over="ignore", invalid="ignore"):
            mu_pow = np.where(mask, mu ** (gam_MH[None, :] + 1.0), 0.0)
            dbeta_dlnm = np.where(mask, (K_MH[None, :] * mu_pow / gam_MH[None, :]) * jac * P_G, 0.0)
        dbeta_dlnm = np.nan_to_num(dbeta_dlnm, nan=0.0, posinf=0.0, neginf=0.0)

        # Integrate over d ln M_H with trapezoid weights
        wMH = np.full_like(self.MH_grid, self.dlnMH)
        wMH[0] *= 0.5
        wMH[-1] *= 0.5
        psi_f = (dbeta_dlnm * (self.pref_MH * wMH)[None, :]).sum(axis=1)

        wm = np.full_like(self.m_grid, self.dlnm)
        wm[0] *= 0.5
        wm[-1] *= 0.5
        f_PBH = float(np.sum(psi_f * wm))
        beta_MH = np.sum(dbeta_dlnm * wm[:, None], axis=0)
        return {
            "f_PBH": f_PBH,
            "psi_f": psi_f,
            "beta_MH": beta_MH,
            "delta_c_rd": dth_rd,
            "delta_c_MH": dth_MH,
            "sigma_c": sig_c,
        }

    def solve_A_for_f(self, target_f, kstar, delta, prescription="TH_NL_QCD",
                      lo=1e-4, hi=2.0):
        """Find log10(A) giving f_PBH = target_f by bisection in log10(f_PBH)."""
        cfg_win = "gauss" if prescription.startswith("G_") else "tophat"
        cfg_T = prescription != "TH_NL_QCD_noT"
        cfg_qphi = prescription != "TH_NL_RD"
        sig_u = self.sigma_c_unitA(kstar, delta, window=cfg_win, use_transfer=cfg_T, use_qcd_phi=cfg_qphi)
        dth_rd = None
        if prescription in ("TH_NL_QCD", "TH_NL_RD", "TH_LIN_QCD", "TH_NL_QCD_HYK",
                            "TH_NL_QCD_noT", "TH_NL_QCD_K33", "TH_NL_QCD_soft"):
            _, _, dth_rd = solve_rm_and_alpha(kstar, delta, use_transfer=cfg_T)

        def g(log10A):
            res = self.compute_mass_function(10.0**log10A, kstar, delta, prescription,
                                             cached_sigma_unit=sig_u, cached_dth_rd=dth_rd)
            val = max(res["f_PBH"], 1e-300)
            return np.log10(val) - np.log10(target_f)

        la_lo, la_hi = np.log10(lo), np.log10(hi)
        f_lo, f_hi = g(la_lo), g(la_hi)
        if f_lo > 0:
            return la_lo
        if f_hi < 0:
            # expand once
            la_hi = np.log10(5.0)
            if g(la_hi) < 0:
                return np.nan
        return float(brentq(g, la_lo, la_hi, xtol=1e-4))
