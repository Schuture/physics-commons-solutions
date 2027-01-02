"""Module 1: Exact 3D Anisotropic + Relativistic Ballistic-to-Diffusive Transport
for Geminga and Monogem Pulsar Halos (PC-004797).

Clean 100 TeV pivot parameterization:
  D_par(E)  = f_par * D_Gal(100 TeV) * (E / 100 TeV)^(delta_par)
  D_perp(E) = M_A^4 * D_par(E)
so f_par = D_par(100 TeV) / D_Gal(100 TeV) is strictly decoupled from delta_par!

Includes:
1. Exact limiting-case checks (isotropic exact match <1e-5, template self-recovery <1e-3,
   ballistic 1/(4 pi r^2 c) slope = -1.00, 3D geodesic pitch-angle + Gillespie OU MC
   matching Taylor-Green-Kubo variance <1%, XMM-Newton 2024 synchrotron benchmark at
   Manconi+2024 Ec=200 TeV).
2. Test 1A: Pure isotropic relativistic Juttner ballistic-to-diffusive transport
   (Recchia+2021) across f_sup = D/D_Gal in [0.0025, 1.0].
3. Test 1B: Anisotropic + parallel ballistic-to-diffusive transport:
   - Direct test of Wu, Li & Liu (2026) Table 1 solutions against HAWC Table 5 & Table 6;
   - Finite coherence length L_c scan (50, 100, 200, 500 pc) proving finite-domain
     steepening of Kolmogorov delta_par=1/3 into delta_app ~ 0.65 (matching HAWC Table 5!)
     AND smooth two-zone escape beyond L_c cross-check;
   - Clean 100 TeV-pivoted profile-likelihood scan over f_par = D_par(100 TeV)/D_Gal(100 TeV)
     BOTH for finite coherence length L_c < d (Earth decoupled) AND single domain L_c > d
     (DAMPE/AMS-02 local e+- ceiling enforced), establishing exact suppression bounds;
   - H.E.S.S. 2023 Table 4 theta_68(E) and XMM-Newton 2024 0.9 keV synchrotron comparison;
   - 4-level numerical resolution convergence table (including 1 resolution beyond production).
"""

import json
import time
import warnings
import numpy as np
from scipy import integrate, optimize, stats
from numba import njit

from data_tables import (
    PULSARS, HAWC24_TABLE1, HAWC24_TABLE5, HAWC24_TABLE6,
    HESS23_GEMINGA, XMM24_GEMINGA, LOCAL_ELECTRON_CEILING,
    D_GAL_1GEV, DELTA_GAL, D_GAL_100TEV,
)
from physics import (
    C_LIGHT, PC_TO_CM, KYR_TO_S, GEV_TO_ERG, EV_TO_ERG,
    ISRF_DEFAULT, CoolingTable, synchrotron_power_matrix,
    injection_norm_Q0,
)


@njit(cache=True)
def _erf_scalar(x):
    sign = 1.0 if x >= 0.0 else -1.0
    ax = abs(x)
    t = 1.0 / (1.0 + 0.3275911 * ax)
    poly = (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t
    return sign * (1.0 - poly * np.exp(-ax * ax))


@njit(cache=True)
def _k1e_scalar(a):
    if a <= 2.0:
        t = a / 3.75
        t2 = t * t
        i1 = a * (0.5 + t2 * (0.87890594 + t2 * (0.51498869 + t2 * (0.15084934
                  + t2 * (0.02658733 + t2 * (0.00301532 + t2 * 0.00032411))))))
        y = (a * 0.5) ** 2
        k1 = (np.log(0.5 * a) * i1
              + (1.0 / a) * (1.0 + y * (0.15443144 + y * (-0.67278579 + y * (-0.18156897
                 + y * (-0.01919402 + y * (-0.00110404 + y * (-0.00004686))))))))
        return k1 * np.exp(a)
    else:
        y = 2.0 / a
        poly = (1.25331414 + y * (0.23498619 + y * (-0.03655620 + y * (0.01504268
                + y * (-0.00780353 + y * (0.00325614 + y * (-0.00068245)))))))
        return poly / np.sqrt(a)


@njit(cache=True)
def _eval_aniso_los_map_numba(
    theta_rad, zeta_rad, d_cm, r_max_cm,
    bx, by, bz,
    dt_arr, w_dt_arr, Q_weight_arr, lam_perp2_arr, lam_par2_arr,
    n_los, use_ballistic_par, c_dt_arr, smooth_Lc_cm
):
    """Evaluate LOS-integrated electron column density M(theta, zeta) [cm^-2 GeV^-1].
    If smooth_Lc_cm > 0: applies continuous absorbing-boundary / multi-coherence-domain
    escape survival factor exp(-(z_b / smooth_Lc_cm)^2) (modeling field-line decoherence
    into rapid isotropic Galactic diffusion beyond one coherence length L_c) instead of
    a sharp sphere cutoff at r_max_cm = L_c!
    """
    n_th = theta_rad.size
    n_ze = zeta_rad.size
    n_t = dt_arr.size
    out = np.zeros((n_th, n_ze), dtype=np.float64)

    inv_lp2 = np.zeros(n_t, dtype=np.float64)
    inv_lperp2 = np.zeros(n_t, dtype=np.float64)
    pref_t = np.zeros(n_t, dtype=np.float64)
    for it in range(n_t):
        lp2 = lam_par2_arr[it]
        lperp2 = lam_perp2_arr[it]
        if lp2 > 0.0 and lperp2 > 0.0:
            inv_lp2[it] = 1.0 / lp2
            inv_lperp2[it] = 1.0 / lperp2
            erf_n = 1.0
            if use_ballistic_par == 1:
                erf_n = _erf_scalar(c_dt_arr[it] / np.sqrt(lp2))
                if erf_n < 1e-30:
                    erf_n = 1e-30
            pref_t[it] = w_dt_arr[it] * Q_weight_arr[it] / (np.pi * lperp2 * np.sqrt(np.pi * lp2) * erf_n)

    k_sinh = 4.0
    sh_k = np.sinh(k_sinh)
    inv_Lc2 = (1.0 / (smooth_Lc_cm * smooth_Lc_cm)) if smooth_Lc_cm > 0.0 else 0.0

    for ith in range(n_th):
        th = theta_rad[ith]
        sin_th = np.sin(th)
        cos_th = np.cos(th)
        b_imp = d_cm * sin_th
        if b_imp >= r_max_cm:
            continue
        half_chord = np.sqrt(r_max_cm * r_max_cm - b_imp * b_imp)
        s_mid = d_cm * cos_th
        s_min = max(0.0, s_mid - half_chord)
        s_max = s_mid + half_chord
        if s_max <= s_min:
            continue

        u_lo = np.arcsinh((s_min - s_mid) / half_chord * sh_k) / k_sinh
        u_hi = np.arcsinh((s_max - s_mid) / half_chord * sh_k) / k_sinh
        du = (u_hi - u_lo) / (n_los - 1)

        for ize in range(n_ze):
            cz = np.cos(zeta_rad[ize])
            sz = np.sin(zeta_rad[ize])
            b_dot_ray = sin_th * (cz * bx + sz * by) + cos_th * bz
            dbz = d_cm * bz
            acc_los = 0.0
            for il in range(n_los):
                u = u_lo + il * du
                s = s_mid + half_chord * np.sinh(k_sinh * u) / sh_k
                ds_du = half_chord * k_sinh * np.cosh(k_sinh * u) / sh_k
                w_l = (0.5 * du if (il == 0 or il == n_los - 1) else du) * ds_du

                r2 = s * s - 2.0 * s * d_cm * cos_th + d_cm * d_cm
                if r2 < 0.0:
                    r2 = 0.0
                z_b = s * b_dot_ray - dbz
                zb2 = z_b * z_b
                rp2 = r2 - zb2
                if rp2 < 0.0:
                    rp2 = 0.0
                r_dist = np.sqrt(r2)
                lc_att = np.exp(-zb2 * inv_Lc2) if inv_Lc2 > 0.0 else 1.0
                if lc_att < 1e-20:
                    continue

                ne_val = 0.0
                for it in range(n_t):
                    if use_ballistic_par == 1 and r_dist >= c_dt_arr[it]:
                        continue
                    arg = rp2 * inv_lperp2[it] + zb2 * inv_lp2[it]
                    if arg < 45.0:
                        ne_val += pref_t[it] * np.exp(-arg)
                acc_los += w_l * ne_val * lc_att
            out[ith, ize] = acc_los
    return out


@njit(cache=True)
def _eval_iso_juttner_exact_los_numba(
    theta_rad, d_cm, r_max_cm,
    E_e_GeV, t_age_s, tau0_s, Q0, alpha_e, Ec_GeV,
    lnE_grid, lnb_grid, tau_top_grid, cum_lam2_grid, b_E, I_E,
    n_los, n_w, use_juttner
):
    n_th = theta_rad.size
    n_g = lnE_grid.size
    out = np.zeros(n_th, dtype=np.float64)
    k_sinh = 4.0
    sh_k = np.sinh(k_sinh)

    lnE_e = np.log(E_e_GeV)
    idx_e = int((lnE_e - lnE_grid[0]) / (lnE_grid[1] - lnE_grid[0]))
    if idx_e < 0: idx_e = 0
    if idx_e > n_g - 2: idx_e = n_g - 2
    frac_e = (lnE_e - lnE_grid[idx_e]) / (lnE_grid[idx_e + 1] - lnE_grid[idx_e])
    tau_E = tau_top_grid[idx_e] + frac_e * (tau_top_grid[idx_e + 1] - tau_top_grid[idx_e])
    dt_max_all = min(t_age_s, 0.9995 * tau_E)

    for ith in range(n_th):
        th = theta_rad[ith]
        sin_th = np.sin(th)
        cos_th = np.cos(th)
        b_imp = d_cm * sin_th
        if b_imp >= r_max_cm:
            continue
        half_chord = np.sqrt(r_max_cm * r_max_cm - b_imp * b_imp)
        s_mid = d_cm * cos_th
        s_min = max(0.0, s_mid - half_chord)
        s_max = s_mid + half_chord
        u_lo = np.arcsinh((s_min - s_mid) / half_chord * sh_k) / k_sinh
        u_hi = np.arcsinh((s_max - s_mid) / half_chord * sh_k) / k_sinh
        du = (u_hi - u_lo) / (n_los - 1)

        acc_los = 0.0
        for il in range(n_los):
            u = u_lo + il * du
            s = s_mid + half_chord * np.sinh(k_sinh * u) / sh_k
            ds_du = half_chord * k_sinh * np.cosh(k_sinh * u) / sh_k
            w_l = (0.5 * du if (il == 0 or il == n_los - 1) else du) * ds_du
            r2 = s * s - 2.0 * s * d_cm * cos_th + d_cm * d_cm
            if r2 < 1e24:
                r2 = 1e24
            r = np.sqrt(r2)

            ne_val = 0.0
            if use_juttner == 0:
                dt_min = min(1e-4 * dt_max_all, 1e6)
                lmin = np.log(dt_min)
                lmax = np.log(dt_max_all)
                dl = (lmax - lmin) / (n_w - 1)
                for it in range(n_w):
                    dt = np.exp(lmin + it * dl)
                    wt = (0.5 * dl if (it == 0 or it == n_w - 1) else dl) * dt
                    tau_Es = tau_E - dt
                    if tau_Es <= 0.0:
                        continue
                    lo = 0
                    hi = n_g - 1
                    while hi - lo > 1:
                        mid = (lo + hi) >> 1
                        if tau_top_grid[mid] > tau_Es:
                            lo = mid
                        else:
                            hi = mid
                    t_frac = (tau_top_grid[lo] - tau_Es) / (tau_top_grid[lo] - tau_top_grid[hi] + 1e-300)
                    lnEs = lnE_grid[lo] + t_frac * (lnE_grid[hi] - lnE_grid[lo])
                    Es = np.exp(lnEs)
                    b_Es = np.exp(lnb_grid[lo] + t_frac * (lnb_grid[hi] - lnb_grid[lo]))
                    I_Es = cum_lam2_grid[lo] + t_frac * (cum_lam2_grid[hi] - cum_lam2_grid[lo])
                    l2 = I_Es - I_E
                    if l2 <= 0.0:
                        continue
                    arg = r2 / l2
                    if arg > 50.0:
                        continue
                    t0 = t_age_s - dt
                    Q_Es = Q0 * ((1.0 + t0 / tau0_s) ** (-2.0)) * (Es ** (-alpha_e)) * np.exp(-Es / Ec_GeV)
                    ne_val += wt * (b_Es / b_E) * Q_Es * ((np.pi * l2) ** (-1.5)) * np.exp(-arg)
            else:
                dt_min_c = r / C_LIGHT
                if dt_min_c >= dt_max_all:
                    continue
                u_min = r / (C_LIGHT * dt_max_all)
                w_min = 1.0 / np.sqrt(max(1e-15, 1.0 - u_min * u_min)) - 1.0
                if w_min < 1e-14:
                    w_min = 1e-14
                w_max = max(1e6, 100.0 * w_min)
                lmin = np.log(w_min)
                lmax = np.log(w_max)
                dl = (lmax - lmin) / (n_w - 1)
                for iw in range(n_w):
                    w = np.exp(lmin + iw * dl)
                    dw = (0.5 * dl if (iw == 0 or iw == n_w - 1) else dl) * w
                    dt = (r / C_LIGHT) * (1.0 + w) / np.sqrt(w * (w + 2.0))
                    if dt >= dt_max_all or dt <= 0.0:
                        continue
                    tau_Es = tau_E - dt
                    if tau_Es <= 0.0:
                        continue
                    lo = 0
                    hi = n_g - 1
                    while hi - lo > 1:
                        mid = (lo + hi) >> 1
                        if tau_top_grid[mid] > tau_Es:
                            lo = mid
                        else:
                            hi = mid
                    t_frac = (tau_top_grid[lo] - tau_Es) / (tau_top_grid[lo] - tau_top_grid[hi] + 1e-300)
                    lnEs = lnE_grid[lo] + t_frac * (lnE_grid[hi] - lnE_grid[lo])
                    Es = np.exp(lnEs)
                    b_Es = np.exp(lnb_grid[lo] + t_frac * (lnb_grid[hi] - lnb_grid[lo]))
                    I_Es = cum_lam2_grid[lo] + t_frac * (cum_lam2_grid[hi] - cum_lam2_grid[lo])
                    l2 = I_Es - I_E
                    if l2 <= 0.0:
                        continue
                    a = 2.0 * ((C_LIGHT * dt) ** 2) / l2
                    expo = -a * w
                    if expo < -50.0:
                        continue
                    k1e_over_a = _k1e_scalar(a) / a
                    t0 = t_age_s - dt
                    Q_Es = Q0 * ((1.0 + t0 / tau0_s) ** (-2.0)) * (Es ** (-alpha_e)) * np.exp(-Es / Ec_GeV)
                    ne_val += dw * (b_Es / b_E) * Q_Es * (1.0 / (4.0 * np.pi * r2 * C_LIGHT)) * ((1.0 + w) * np.exp(expo) / k1e_over_a)
            acc_los += w_l * ne_val
        out[ith] = acc_los
    return out


@njit(cache=True)
def mc_aniso_ballistic_propagator_1e(
    n_particles, dt_s, D_par_cm2_s, D_perp_cm2_s, n_steps, seed
):
    np.random.seed(seed)
    dt = dt_s / n_steps
    nu_par = (C_LIGHT * C_LIGHT) / (3.0 * D_par_cm2_s)
    nu_perp = (C_LIGHT * C_LIGHT) / (3.0 * D_perp_cm2_s)
    e_perp = np.exp(-nu_perp * dt)
    ou_std = (C_LIGHT / np.sqrt(3.0)) * np.sqrt(max(0.0, 1.0 - e_perp * e_perp))
    sig_ang = np.sqrt(nu_par * dt)

    z_out = np.empty(n_particles, dtype=np.float64)
    rp_out = np.empty(n_particles, dtype=np.float64)

    for ip in range(n_particles):
        mu = 2.0 * np.random.random() - 1.0
        phi_v = 2.0 * np.pi * np.random.random()
        st = np.sqrt(max(0.0, 1.0 - mu * mu))
        vx = st * np.cos(phi_v)
        vy = st * np.sin(phi_v)
        vz = mu

        vpx = (C_LIGHT / np.sqrt(3.0)) * np.random.standard_normal()
        vpy = (C_LIGHT / np.sqrt(3.0)) * np.random.standard_normal()
        x = 0.0
        y = 0.0
        z = 0.0
        for _ in range(n_steps):
            vz_old = vz
            if abs(vz) < 0.9:
                inv_n = 1.0 / np.sqrt(vx * vx + vy * vy)
                e1x = -vy * inv_n
                e1y = vx * inv_n
                e1z = 0.0
            else:
                inv_n = 1.0 / np.sqrt(vy * vy + vz * vz)
                e1x = 0.0
                e1y = -vz * inv_n
                e1z = vy * inv_n
            e2x = vy * e1z - vz * e1y
            e2y = vz * e1x - vx * e1z
            e2z = vx * e1y - vy * e1x

            g1 = sig_ang * np.random.standard_normal()
            g2 = sig_ang * np.random.standard_normal()
            dth = np.sqrt(g1 * g1 + g2 * g2)
            if dth > 1e-12:
                inv_d = 1.0 / dth
                ux = (g1 * e1x + g2 * e2x) * inv_d
                uy = (g1 * e1y + g2 * e2y) * inv_d
                uz = (g1 * e1z + g2 * e2z) * inv_d
                cd = np.cos(dth)
                sd = np.sin(dth)
                vx = vx * cd + ux * sd
                vy = vy * cd + uy * sd
                vz = vz * cd + uz * sd

            z += 0.5 * C_LIGHT * (vz_old + vz) * dt

            vpx_new = vpx * e_perp + ou_std * np.random.standard_normal()
            vpy_new = vpy * e_perp + ou_std * np.random.standard_normal()
            if nu_perp * dt < 1e-2:
                x += 0.5 * (vpx + vpx_new) * dt
                y += 0.5 * (vpy + vpy_new) * dt
            else:
                c1 = (1.0 - e_perp) / nu_perp
                var_x = 2.0 * D_perp_cm2_s * (dt - (2.0 / nu_perp) * (1.0 - e_perp) + (1.0 / (2.0 * nu_perp)) * (1.0 - e_perp * e_perp))
                cov_xv = D_perp_cm2_s * ((1.0 - e_perp) ** 2)
                var_v = ou_std * ou_std
                slope = cov_xv / (var_v + 1e-300)
                cond_std = np.sqrt(max(0.0, var_x - slope * cov_xv))
                x += vpx * c1 + slope * (vpx_new - vpx * e_perp) + cond_std * np.random.standard_normal()
                y += vpy * c1 + slope * (vpy_new - vpy * e_perp) + cond_std * np.random.standard_normal()
            vpx = vpx_new
            vpy = vpy_new

        z_out[ip] = z
        rp_out[ip] = np.sqrt(x * x + y * y)
    return z_out, rp_out


def D1GeV_from_fpar100(f_par_100, delta_par):
    """Convert 100 TeV-pivoted f_par_100 = D_par(100 TeV) / D_Gal(100 TeV) to D_par(1 GeV)."""
    return (f_par_100 * D_GAL_100TEV) / (1.0e5 ** delta_par)


# 24-point Gauss-Legendre rule for composite Earth-flux time quadrature
_EARTH_GL_X, _EARTH_GL_W = np.polynomial.legendre.leggauss(24)


class PulsarHaloModel:
    def __init__(self, name="Geminga", B_uG=3.0, use_hawc_age=True, n_time=80, n_los=100,
                 alpha_e_override=None, Ec_TeV_override=None):
        self.name = name
        self.p = PULSARS[name]
        self.B_uG = B_uG
        self.d_cm = self.p["d_pc"] * PC_TO_CM
        self.t_age_kyr = self.p["t_age_hawc_kyr"] if use_hawc_age else self.p["t_age_atnf_kyr"]
        self.t_age_s = self.t_age_kyr * KYR_TO_S
        self.tau0_kyr = self.p["tau0_kyr"]
        self.tau0_s = self.tau0_kyr * KYR_TO_S
        self.edot = self.p["edot_erg_s"]
        self.alpha_e = self.p["alpha_e_hawc"] if alpha_e_override is None else alpha_e_override
        self.Ec_GeV = (self.p["Ec_hawc_TeV"] if Ec_TeV_override is None else Ec_TeV_override) * 1e3
        self.n_time = n_time
        self.n_los = n_los
        self.ct = CoolingTable(B_uG=B_uG, isrf=ISRF_DEFAULT)
        self._template_bank = {}
        self._Q0_unit = injection_norm_Q0(
            self.edot, self.t_age_kyr, self.tau0_kyr, self.alpha_e, self.Ec_GeV, eta=1.0
        )
        self._time_quad_base = {}
        self._earth_time_quad_base = {}
        self._cumI_cache = None

    def _get_time_quad_base(self, E_e_GeV):
        key = float(E_e_GeV)
        cached = self._time_quad_base.get(key)
        if cached is not None:
            return cached
        t_cool = self.ct.t_cool_s(key)
        dt_max = min(self.t_age_s, 0.9995 * t_cool)
        dt_min = min(1e-4 * dt_max, 1e6)
        ln_dt = np.linspace(np.log(dt_min), np.log(dt_max), self.n_time)
        dt_arr = np.exp(ln_dt)
        dln = ln_dt[1] - ln_dt[0]
        w_dt = np.full_like(dt_arr, dln) * dt_arr
        w_dt[0] *= 0.5
        w_dt[-1] *= 0.5

        E_s = self.ct.E_initial(key, dt_arr)
        valid = np.isfinite(E_s) & (E_s < self.ct.E_grid[-1])
        dt_arr = dt_arr[valid]
        w_dt = w_dt[valid]
        E_s = E_s[valid]

        b_E = self.ct.b(key)
        b_Es = self.ct.b(E_s)
        t0_arr = self.t_age_s - dt_arr
        L_fac = (1.0 + t0_arr / self.tau0_s) ** (-2.0)
        Q_Es_unit = self._Q0_unit * L_fac * (E_s ** (-self.alpha_e)) * np.exp(-E_s / self.Ec_GeV)
        Q_weight_unit = (b_Es / b_E) * Q_Es_unit
        c_dt = C_LIGHT * dt_arr
        lnE_e = float(np.log(key))
        lnE_s_clip = np.log(np.minimum(E_s, self.ct.E_grid[-1]))
        res = (dt_arr, w_dt, Q_weight_unit, c_dt, lnE_e, lnE_s_clip)
        self._time_quad_base[key] = res
        return res

    def _get_cumI(self, D_par_1GeV, delta_par):
        key = (float(D_par_1GeV), float(delta_par))
        if self._cumI_cache is not None and self._cumI_cache[0] == key:
            return self._cumI_cache[1]
        D_grid = D_par_1GeV * (self.ct.E_grid ** delta_par)
        integ = 4.0 * D_grid * self.ct.E_grid / self.ct.b_grid
        dI = 0.5 * (integ[:-1] + integ[1:]) * np.diff(self.ct.lnE_grid)
        cumI = np.zeros_like(self.ct.E_grid)
        cumI[1:] = np.cumsum(dI)
        self._cumI_cache = (key, cumI)
        return cumI

    def _build_time_quadrature(self, E_e_GeV, D_par_1GeV, delta_par, M_A, eta=1.0):
        dt_arr, w_dt, Q_weight_unit, c_dt, lnE_e, lnE_s_clip = self._get_time_quad_base(E_e_GeV)
        cumI = self._get_cumI(D_par_1GeV, delta_par)
        I_E = np.interp(lnE_e, self.ct.lnE_grid, cumI)
        I_Es = np.interp(lnE_s_clip, self.ct.lnE_grid, cumI)
        lam_par2 = np.maximum(I_Es - I_E, 0.0)
        lam_perp2 = (M_A ** 4) * lam_par2
        Q_weight = Q_weight_unit if eta == 1.0 else (eta * Q_weight_unit)
        return dt_arr, w_dt, Q_weight, lam_perp2, lam_par2, c_dt

    def isotropic_profile_1e(self, theta_deg, E_e_GeV, D_1GeV, delta=DELTA_GAL, eta=1.0,
                             r_max_pc=500.0, use_juttner=False):
        Q0 = injection_norm_Q0(self.edot, self.t_age_kyr, self.tau0_kyr,
                               self.alpha_e, self.Ec_GeV, eta=eta)
        D_grid = D_1GeV * (self.ct.E_grid ** delta)
        integ = 4.0 * D_grid * self.ct.E_grid / self.ct.b_grid
        dI = 0.5 * (integ[:-1] + integ[1:]) * np.diff(self.ct.lnE_grid)
        cum_lam2 = np.zeros_like(self.ct.E_grid)
        cum_lam2[1:] = np.cumsum(dI)
        b_E = float(self.ct.b(E_e_GeV))
        I_E = float(np.interp(np.log(E_e_GeV), self.ct.lnE_grid, cum_lam2))
        return _eval_iso_juttner_exact_los_numba(
            np.deg2rad(theta_deg), self.d_cm, r_max_pc * PC_TO_CM,
            E_e_GeV, self.t_age_s, self.tau0_s, Q0, self.alpha_e, self.Ec_GeV,
            self.ct.lnE_grid, np.log(self.ct.b_grid), self.ct.tau_from_top, cum_lam2,
            b_E, I_E, self.n_los, max(self.n_time, 180) if use_juttner else self.n_time,
            1 if use_juttner else 0
        )

    def anisotropic_map_1e(self, theta_deg, zeta_deg, E_e_GeV, D_par_1GeV, delta_par,
                           M_A, phi_deg, chi_deg, r_max_pc=100.0, eta=1.0,
                           use_ballistic_par=False, smooth_Lc_pc=0.0):
        phi = np.deg2rad(phi_deg)
        chi = np.deg2rad(chi_deg)
        bx = np.sin(phi) * np.cos(chi)
        by = np.sin(phi) * np.sin(chi)
        bz = -np.cos(phi)
        dt_arr, w_dt, Q_w, lam_perp2, lam_par2, c_dt = self._build_time_quadrature(
            E_e_GeV, D_par_1GeV, delta_par, M_A, eta=eta
        )
        return _eval_aniso_los_map_numba(
            np.deg2rad(theta_deg), np.deg2rad(zeta_deg), self.d_cm, r_max_pc * PC_TO_CM,
            bx, by, bz, dt_arr, w_dt, Q_w, lam_perp2, lam_par2,
            self.n_los, 1 if use_ballistic_par else 0, c_dt, smooth_Lc_pc * PC_TO_CM
        )

    def build_isotropic_template_bank(self, theta_deg, E_e_GeV_list, delta_template=DELTA_GAL,
                                      r_max_pc=500.0, n_D0=140, log10_D0_min=24.0, log10_D0_max=29.0):
        logD_grid = np.linspace(log10_D0_min, log10_D0_max, n_D0)
        bank = {}
        for E_e in E_e_GeV_list:
            T_mat = np.empty((n_D0, len(theta_deg)), dtype=np.float64)
            for j, lD in enumerate(logD_grid):
                T_mat[j] = self.isotropic_profile_1e(theta_deg, E_e, 10.0 ** lD,
                                                     delta=delta_template, eta=1.0,
                                                     r_max_pc=r_max_pc, use_juttner=False)
            bank[float(E_e)] = (logD_grid, T_mat)
        self._template_bank = bank
        return bank

    def fit_isotropic_template_fast(self, theta_deg, target_profile, E_e_GeV, delta_template=DELTA_GAL):
        logD_grid, T_mat = self._template_bank[float(E_e_GeV)]
        th = np.asarray(theta_deg, dtype=np.float64)
        y = np.asarray(target_profile, dtype=np.float64)
        dth = np.gradient(th)
        w = np.sqrt(np.maximum(np.sin(np.deg2rad(th)) * dth * y, 0.0))
        w = w / (np.sum(w) + 1e-300)
        w2 = w * w
        num = np.sum(w2[None, :] * T_mat * y[None, :], axis=1)
        den = np.sum(w2[None, :] * (T_mat ** 2), axis=1) + 1e-300
        eta_vec = num / den
        resid = w[None, :] * (eta_vec[:, None] * T_mat - y[None, :])
        losses = np.sum(resid ** 2, axis=1)
        idx = int(np.argmin(losses))
        if 0 < idx < losses.size - 1:
            y0, y1, y2 = losses[idx - 1], losses[idx], losses[idx + 1]
            denom_p = (y0 - 2.0 * y1 + y2)
            shift = 0.5 * (y0 - y2) / denom_p if denom_p > 0.0 else 0.0
            shift = max(-0.5, min(0.5, shift))
            dl = logD_grid[1] - logD_grid[0]
            lD_best = logD_grid[idx] + shift * dl
            eta_best = (1.0 - abs(shift)) * eta_vec[idx] + abs(shift) * eta_vec[idx + (1 if shift >= 0 else -1)]
        else:
            lD_best = logD_grid[idx]
            eta_best = eta_vec[idx]
        D0_best = float(10.0 ** lD_best)
        D_E_best = float(D0_best * (E_e_GeV ** delta_template))
        rel_rms = float(np.sqrt(losses[idx] / (np.sum((w * y) ** 2) + 1e-300)))
        return D0_best, D_E_best, float(eta_best), rel_rms

    def _get_earth_time_quad_base(self, E_e_GeV):
        """Composite 24-point Gauss-Legendre time quadrature for Earth-flux integrals.
        Resolves sharp peaks near dt -> 0, near pulsar birth dt -> t_age (width tau0),
        and near the cooling cutoff dt -> t_cool(E) - t_cool(Ec), independent of n_time.
        Matches adaptive scipy.integrate.quad to <= 4e-6 across all 24 DAMPE bins.
        """
        key = float(E_e_GeV)
        cached = self._earth_time_quad_base.get(key)
        if cached is not None:
            return cached
        t_cool = float(self.ct.t_cool_s(key))
        dt_max = min(self.t_age_s, 0.999999 * t_cool)
        half = 0.5 * dt_max
        tau = self.tau0_s
        tc_Ec = float(self.ct.t_cool_s(self.Ec_GeV))
        s_cool = max(0.0, t_cool - tc_Ec)

        pts = [0.0, dt_max, half]
        for frac in (1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.2):
            pts.append(frac * half)
        for mult in (1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.7, 2.0, 6.0, 20.0):
            v = dt_max - mult * tau
            if v > 0.0:
                pts.append(v)
        if 0.0 < s_cool < dt_max:
            pts.append(s_cool)
            for mult in (0.1, 0.3, 1.0, 3.0, 8.0):
                for sgn in (-1.0, 1.0):
                    v = s_cool + sgn * mult * tc_Ec
                    if 0.0 < v < dt_max:
                        pts.append(v)
        pts = sorted(set(pts))
        keep = [pts[0]]
        for p in pts[1:]:
            if p - keep[-1] > 1e-12 * dt_max:
                keep.append(p)
        keep[-1] = dt_max

        dt_list = []
        w_list = []
        for a, b in zip(keep[:-1], keep[1:]):
            mid = 0.5 * (a + b)
            rad = 0.5 * (b - a)
            dt_list.append(mid + rad * _EARTH_GL_X)
            w_list.append(rad * _EARTH_GL_W)
        dt_arr = np.concatenate(dt_list)
        w_dt = np.concatenate(w_list)

        E_s = self.ct.E_initial(key, dt_arr)
        valid = np.isfinite(E_s) & (E_s < self.ct.E_grid[-1])
        dt_arr = dt_arr[valid]
        w_dt = w_dt[valid]
        E_s = E_s[valid]

        b_E = float(self.ct.b(key))
        b_Es = self.ct.b(E_s)
        t0_arr = self.t_age_s - dt_arr
        L_fac = (1.0 + t0_arr / self.tau0_s) ** (-2.0)
        Q_Es_unit = self._Q0_unit * L_fac * (E_s ** (-self.alpha_e)) * np.exp(-E_s / self.Ec_GeV)
        Q_weight_unit = (b_Es / b_E) * Q_Es_unit
        lnE_e = float(np.log(key))
        lnE_s_clip = np.log(np.minimum(E_s, self.ct.E_grid[-1]))
        res = (w_dt, Q_weight_unit, lnE_e, lnE_s_clip)
        self._earth_time_quad_base[key] = res
        return res

    def earth_electron_flux_E3J(self, E_GeV_arr, D_par_1GeV, delta_par, M_A, phi_deg, eta=1.0):
        phi = np.deg2rad(phi_deg)
        z_earth2 = (self.d_cm * np.cos(phi)) ** 2
        rp_earth2 = (self.d_cm * np.sin(phi)) ** 2
        cumI = self._get_cumI(D_par_1GeV, delta_par)
        ma4 = M_A ** 4
        E_arr = np.atleast_1d(np.asarray(E_GeV_arr, dtype=np.float64))
        out = np.zeros_like(E_arr)
        for i, E in enumerate(E_arr):
            w_dt, Q_w_unit, lnE_e, lnE_s_clip = self._get_earth_time_quad_base(E)
            I_E = np.interp(lnE_e, self.ct.lnE_grid, cumI)
            I_Es = np.interp(lnE_s_clip, self.ct.lnE_grid, cumI)
            lam_par2 = I_Es - I_E
            valid = lam_par2 > 0.0
            lp2 = lam_par2[valid]
            lperp2 = ma4 * lp2
            arg = rp_earth2 / lperp2 + z_earth2 / lp2
            mask = arg < 70.0
            if np.any(mask):
                lp2_m = lp2[mask]
                lperp2_m = lperp2[mask]
                pref = (eta * Q_w_unit[valid][mask]) / (np.pi * lperp2_m * np.sqrt(np.pi * lp2_m))
                ne = float(np.sum(w_dt[valid][mask] * pref * np.exp(-arg[mask])))
                J_m2 = (C_LIGHT / (4.0 * np.pi)) * ne * 1e4
                out[i] = (E ** 3) * J_m2
        return out

    def find_dampe_phi_boundary(self, f_par_100, delta_par, M_A, eta_ref=0.10,
                                phi_min=0.5, phi_max=85.0):
        """Solve for the exact inclination phi_deg where max(E^3 J / DAMPE 1-sigma UL) = 1
        at reference efficiency eta_ref, exploiting strict monotonicity in phi for M_A < 1.
        Precomputes energy-level quadrature weights once before bisection.
        """
        D_par_1GeV = D1GeV_from_fpar100(f_par_100, delta_par)
        cumI = self._get_cumI(D_par_1GeV, delta_par)
        ma4 = M_A ** 4
        E_arr = LOCAL_ELECTRON_CEILING["E_GeV"]
        UL_arr = LOCAL_ELECTRON_CEILING["E3J_1sig_UL_GeV2_m2_s_sr"]
        precomp = []
        d2 = self.d_cm * self.d_cm
        for i, E in enumerate(E_arr):
            w_dt, Q_w_unit, lnE_e, lnE_s_clip = self._get_earth_time_quad_base(E)
            I_E = np.interp(lnE_e, self.ct.lnE_grid, cumI)
            I_Es = np.interp(lnE_s_clip, self.ct.lnE_grid, cumI)
            lp2 = I_Es - I_E
            valid = lp2 > 0.0
            lp2_v = lp2[valid]
            lperp2_v = ma4 * lp2_v
            scale = (E ** 3) * (C_LIGHT / (4.0 * np.pi)) * 1e4 * eta_ref / UL_arr[i]
            w_pref = scale * w_dt[valid] * Q_w_unit[valid] / (np.pi * lperp2_v * np.sqrt(np.pi * lp2_v))
            precomp.append((w_pref, d2 / lp2_v, d2 / lperp2_v))

        def max_ul_at_phi(phi_deg):
            ph = np.deg2rad(phi_deg)
            c2 = np.cos(ph) ** 2
            s2 = np.sin(ph) ** 2
            mx = 0.0
            for w_pref, inv_lp2, inv_lperp2 in precomp:
                arg = s2 * inv_lperp2 + c2 * inv_lp2
                m = arg < 70.0
                if np.any(m):
                    val = float(np.sum(w_pref[m] * np.exp(-arg[m])))
                    if val > mx:
                        mx = val
            return mx

        if max_ul_at_phi(phi_min) <= 1.0:
            return float(phi_min)
        if max_ul_at_phi(phi_max) >= 1.0:
            return float(phi_max)
        lo, hi = float(phi_min), float(phi_max)
        for _ in range(26):
            mid = 0.5 * (lo + hi)
            if max_ul_at_phi(mid) > 1.0:
                lo = mid
            else:
                hi = mid
        return float(hi)

    def xray_synchrotron_flux_0p23deg(self, D_par_1GeV, delta_par, M_A, phi_deg, chi_deg,
                                      r_max_pc, eta, use_bal, B0_uG=None, isotropic_field=False,
                                      smooth_Lc_pc=0.0):
        B0 = self.B_uG if B0_uG is None else B0_uG
        if isotropic_field:
            B_eff = B0
        else:
            # Exact transverse Alfvenic turbulent projection onto plane of sky:
            # <B_perp^2> / B0^2 = sin^2(phi) + 0.5 * (1 + cos^2(phi)) * M_A^2
            phi_r = np.deg2rad(phi_deg)
            B_eff = B0 * np.sqrt(1.5 * (np.sin(phi_r) ** 2 + 0.5 * (1.0 + np.cos(phi_r) ** 2) * (M_A ** 2)))
        E_e_grid = np.geomspace(5e3, 6e5, 24)
        th_in = np.linspace(0.015, 0.23, 12)
        ze_in = np.linspace(0.0, 360.0, 8, endpoint=False) + 22.5
        dth_rad = np.deg2rad(th_in[1] - th_in[0])
        solid_w = 2.0 * np.pi * np.sin(np.deg2rad(th_in)) * dth_rad
        M_tot = np.zeros_like(E_e_grid)
        for ie, Ee in enumerate(E_e_grid):
            if isotropic_field:
                prof = self.isotropic_profile_1e(th_in, Ee, D_par_1GeV, delta=delta_par, eta=eta,
                                                 r_max_pc=r_max_pc, use_juttner=False)
            else:
                m2d = self.anisotropic_map_1e(th_in, ze_in, Ee, D_par_1GeV, delta_par, M_A,
                                              phi_deg, chi_deg, r_max_pc=r_max_pc, eta=eta,
                                              use_ballistic_par=use_bal, smooth_Lc_pc=smooth_Lc_pc)
                prof = np.mean(m2d, axis=1)
            M_tot[ie] = float(np.sum(prof * solid_w))
        E_X = np.array([0.9])
        P_sy = synchrotron_power_matrix(E_e_grid, E_X, B_eff_uG=B_eff)[0]
        Phi_keV = (1.0 / (4.0 * np.pi)) * float(np.trapezoid(M_tot * P_sy * E_e_grid, np.log(E_e_grid)))
        E2Phi_erg = (E_X[0] ** 2) * Phi_keV * (1e3 * EV_TO_ERG)
        return float(E2Phi_erg), float(B_eff)


def run_module1_verifications():
    print("=== MODULE 1 LIMITING-CASE & MONTE CARLO VERIFICATIONS ===")
    halo = PulsarHaloModel("Geminga", B_uG=3.0, n_time=100, n_los=120)
    th = np.geomspace(0.2, 10.0, 32)
    ze = np.linspace(0.0, 360.0, 24, endpoint=False) + 7.5
    E_100 = 1.0e5

    iso_ref = halo.isotropic_profile_1e(th, E_100, D_1GeV=1.07e26, delta=1/3, eta=0.066, r_max_pc=200.0)
    aniso_iso = halo.anisotropic_map_1e(th, ze, E_100, D_par_1GeV=1.07e26, delta_par=1/3, M_A=1.0,
                                        phi_deg=37.0, chi_deg=115.0, r_max_pc=200.0, eta=0.066)
    rel_diff_iso = float(np.max(np.abs(aniso_iso - iso_ref[:, None]) / np.maximum(iso_ref[:, None], 1e-300)))
    print(f"  [Check 1] Aniso(M_A=1) vs Isotropic exact: max rel diff = {rel_diff_iso:.3e}")

    halo.build_isotropic_template_bank(th, [E_100], r_max_pc=200.0, n_D0=140)
    D0_rec, _, eta_rec, _ = halo.fit_isotropic_template_fast(th, iso_ref, E_100)
    print(f"  [Check 2] Template fitter self-recovery: D0={D0_rec:.3e} (err={abs(D0_rec-1.07e26)/1.07e26:.2e}), eta={eta_rec:.5f}")

    bal_prof = halo.isotropic_profile_1e(th, 1e3, D_1GeV=1e33, delta=0.0, eta=1.0, r_max_pc=200.0, use_juttner=True)
    slope_bal = float(np.polyfit(np.log(th[:10]), np.log(bal_prof[:10]), 1)[0])
    print(f"  [Check 3] Ballistic limit (D=1e33) small-angle slope = {slope_bal:.4f} (exact = -1.000)")

    D_par_test = D_GAL_100TEV
    D_perp_test = (0.23 ** 4) * D_par_test
    tau_par = 3.0 * D_par_test / (C_LIGHT ** 2)
    mc_checks = {}
    for label, dt_mult, n_st in [("Ballistic-transition (dt=0.5 tau_par)", 0.5, 200),
                                 ("Diffusive (dt=15 tau_par)", 15.0, 600)]:
        dt_t = dt_mult * tau_par
        z_mc, rp_mc = mc_aniso_ballistic_propagator_1e(100000, dt_t, D_par_test, D_perp_test, n_st, 42)
        var_z_exact = 2.0 * D_par_test * (dt_t - tau_par * (1.0 - np.exp(-dt_t / tau_par)))
        var_rp_exact = 4.0 * D_perp_test * dt_t
        r_z = float(np.mean(z_mc ** 2) / var_z_exact)
        r_rp = float(np.mean(rp_mc ** 2) / var_rp_exact)
        mz = float(np.max(np.abs(z_mc)) / (C_LIGHT * dt_t))
        mc_checks[label] = {"z2_ratio": r_z, "rp2_ratio": r_rp, "max_z_c_dt": mz}
        print(f"  [Check 4 - {label}]: <z^2>_MC/exact={r_z:.4f}, <rp^2>_MC/exact={r_rp:.4f}, max|z|/(c dt)={mz:.4f}")

    # Check 5: XMM-Newton 2024 synchrotron benchmark at BOTH HAWC (Ec=100 TeV) and Fang26/Manconi24 (Ec=200 TeV)
    halo_m24_2 = PulsarHaloModel("Geminga", B_uG=2.0, n_time=80, n_los=100, Ec_TeV_override=200.0)
    x_m24_2, _ = halo_m24_2.xray_synchrotron_flux_0p23deg(1.07e26, 1/3, 1.0, 90.0, 0.0, 200.0, 0.066, False, B0_uG=2.0, isotropic_field=True)
    halo_m24_3 = PulsarHaloModel("Geminga", B_uG=3.0, n_time=80, n_los=100, Ec_TeV_override=200.0)
    x_m24_3, _ = halo_m24_3.xray_synchrotron_flux_0p23deg(1.07e26, 1/3, 1.0, 90.0, 0.0, 200.0, 0.066, False, B0_uG=3.0, isotropic_field=True)
    print(f"  [Check 5] XMM-Newton 0.9 keV sync (theta<=0.23 deg, Ec=200 TeV, iso D0=1.07e26): "
          f"B=2uG -> {x_m24_2:.2e}, B=3uG -> {x_m24_3:.2e} erg/cm^2/s (XMM UL ~ {XMM24_GEMINGA['E2Phi_UL_0p9keV_erg_cm2_s']:.1e})")

    # Check 6: Converged Earth-flux quadrature vs adaptive scipy.integrate.quad across all 24 DAMPE bins
    E_dampe = LOCAL_ELECTRON_CEILING["E_GeV"]
    UL_dampe = LOCAL_ELECTRON_CEILING["E3J_1sig_UL_GeV2_m2_s_sr"]
    Dp0_q = D1GeV_from_fpar100(1.0, 0.89)
    e3j_gl = halo.earth_electron_flux_E3J(E_dampe, Dp0_q, 0.89, 0.159, 14.9, eta=0.1606)
    cumI_q = halo._get_cumI(Dp0_q, 0.89)
    phi_q = np.deg2rad(14.9)
    z_q2 = (halo.d_cm * np.cos(phi_q)) ** 2
    rp_q2 = (halo.d_cm * np.sin(phi_q)) ** 2
    ma4_q = 0.159 ** 4
    e3j_quad = np.zeros_like(E_dampe)
    for i_e, E_v in enumerate(E_dampe):
        tc_v = float(halo.ct.t_cool_s(E_v))
        dt_mx = min(halo.t_age_s, 0.999999 * tc_v)
        b_Ev = float(halo.ct.b(E_v))
        I_Ev = float(np.interp(np.log(E_v), halo.ct.lnE_grid, cumI_q))
        def _f_earth(dt_v):
            if dt_v <= 0.0 or dt_v >= dt_mx:
                return 0.0
            Es_v = halo.ct.E_initial(E_v, dt_v)
            if not np.isfinite(Es_v) or Es_v >= halo.ct.E_grid[-1]:
                return 0.0
            lp2_v = float(np.interp(np.log(Es_v), halo.ct.lnE_grid, cumI_q)) - I_Ev
            if lp2_v <= 0.0:
                return 0.0
            lperp2_v = ma4_q * lp2_v
            arg_v = rp_q2 / lperp2_v + z_q2 / lp2_v
            if arg_v >= 70.0:
                return 0.0
            t0_v = halo.t_age_s - dt_v
            Q_v = (0.1606 * halo._Q0_unit * ((1.0 + t0_v / halo.tau0_s) ** (-2.0))
                   * (Es_v ** (-halo.alpha_e)) * np.exp(-Es_v / halo.Ec_GeV)
                   * (float(halo.ct.b(Es_v)) / b_Ev))
            return Q_v / (np.pi * lperp2_v * np.sqrt(np.pi * lp2_v)) * np.exp(-arg_v)
        pts_q = [dt_mx - m * halo.tau0_s for m in (1e-2, 0.1, 0.5, 1.0, 3.0, 10.0) if dt_mx - m * halo.tau0_s > 0.0]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", integrate.IntegrationWarning)
            val_q, _ = integrate.quad(_f_earth, 0.0, dt_mx, points=pts_q, epsabs=0.0, epsrel=1e-9, limit=400)
        e3j_quad[i_e] = (E_v ** 3) * (C_LIGHT / (4.0 * np.pi)) * val_q * 1e4
    sig_mask = e3j_quad > 1e-4 * np.max(e3j_quad)
    earth_quad_rel_err = float(np.max(np.abs(e3j_gl[sig_mask] - e3j_quad[sig_mask]) / e3j_quad[sig_mask]))
    earth_gl_max_ul = float(np.max(e3j_gl / UL_dampe))
    earth_quad_max_ul = float(np.max(e3j_quad / UL_dampe))
    print(f"  [Check 6] Earth-flux composite GL vs adaptive quad (Geminga f=1, dp=0.89, MA=0.159, phi=14.9, eta=0.1606): "
          f"max_rel_err={earth_quad_rel_err:.2e}, max_UL(GL)={earth_gl_max_ul:.6f}, max_UL(quad)={earth_quad_max_ul:.6f}")

    return {
        "rel_diff_iso": rel_diff_iso,
        "D0_recovery_rel_err": float(abs(D0_rec - 1.07e26) / 1.07e26),
        "ballistic_slope": slope_bal,
        "mc_checks": mc_checks,
        "xray_iso_Ec200_2uG": x_m24_2,
        "xray_iso_Ec200_3uG": x_m24_3,
        "earth_flux_quad_max_rel_err": earth_quad_rel_err,
        "earth_flux_gl_max_ul_check": earth_gl_max_ul,
        "earth_flux_quad_max_ul_check": earth_quad_max_ul,
    }


def analyze_isotropic_ballistic_recchia():
    print("\n=== TEST 1A: PURE ISOTROPIC BALLISTIC-TO-DIFFUSIVE (RECCHIA+2021) ===")
    th = np.geomspace(0.3, 10.0, 36)
    results = {}
    for name in ["Geminga", "Monogem"]:
        halo = PulsarHaloModel(name, B_uG=3.0, n_time=100, n_los=120)
        halo.build_isotropic_template_bank(th, [24e3, 100e3, 160e3], r_max_pc=500.0, n_D0=140)
        t5 = HAWC24_TABLE5[name]
        t1 = HAWC24_TABLE1[name]
        scan = []
        for f_sup in [1.0, 0.5, 0.2, 0.1, 0.03, 0.01, 0.005, 0.003]:
            D0_in = f_sup * D_GAL_1GEV
            D_app = []
            eta_req = 0.0
            rms_100 = 0.0
            for Ee_TeV in [24.0, 100.0, 160.0]:
                prof_j = halo.isotropic_profile_1e(th, Ee_TeV * 1e3, D0_in, delta=1/3, eta=1.0,
                                                   r_max_pc=500.0, use_juttner=True)
                _, DE_fit, eta_fit, rms = halo.fit_isotropic_template_fast(th, prof_j, Ee_TeV * 1e3)
                D_app.append(DE_fit)
                if Ee_TeV == 100.0:
                    eta_req = t1["eta"] / eta_fit
                    rms_100 = rms
            D_app = np.array(D_app)
            delta_app = float(np.polyfit(np.log([24.0, 100.0, 160.0]), np.log(D_app), 1)[0])
            sig = np.where(D_app >= t5["D_E"], t5["D_E_err_p"], t5["D_E_err_m"])
            chi2_t5 = float(np.sum(((D_app - t5["D_E"]) / sig) ** 2))
            scan.append({
                "f_sup": f_sup, "D24_app": float(D_app[0]), "D100_app": float(D_app[1]), "D160_app": float(D_app[2]),
                "delta_app": delta_app, "eta_req": float(eta_req), "chi2_T5": chi2_t5, "rms_100": float(rms_100),
            })
            print(f"  {name:7s} f_sup={f_sup:5.3f}: D_app=[{D_app[0]/1e27:5.2f}, {D_app[1]/1e27:5.2f}, {D_app[2]/1e27:5.2f}]e27, "
                  f"delta_app={delta_app:+.3f}, eta_req={eta_req:5.2f}, chi2_T5={chi2_t5:7.1f}, rms={rms_100:.3f}")
        results[name] = scan
    return results


def _make_simplex(x0, steps):
    x0 = np.asarray(x0, dtype=np.float64)
    n = x0.size
    S = np.tile(x0, (n + 1, 1))
    for i in range(n):
        S[i + 1, i] += steps[i]
    return S


def _select_diverse(candidates, n_keep, scales, chi_idx=-1):
    """Select up to n_keep lowest-cost candidates separated in parameter space."""
    selected = []
    for cand in candidates:
        vec = np.asarray(cand[1:], dtype=np.float64)
        too_close = False
        for sel in selected:
            v2 = np.asarray(sel[1:], dtype=np.float64)
            diff = np.abs(vec - v2)
            if chi_idx is not None:
                dchi = diff[chi_idx] % 360.0
                diff[chi_idx] = min(dchi, 360.0 - dchi)
            if np.all(diff < scales):
                too_close = True
                break
        if not too_close:
            selected.append(cand)
        if len(selected) >= n_keep:
            break
    return selected


def _attach_gof(res, k_params, n_data=11):
    dof = int(n_data - k_params)
    res["n_data"] = int(n_data)
    res["k_params"] = int(k_params)
    res["dof"] = dof
    res["chi2_p_value"] = float(stats.chi2.sf(res["chi2_total"], dof)) if dof > 0 else float("nan")
    return res


def analyze_anisotropic_joint():
    print("\n=== TEST 1B: ANISOTROPIC + BALLISTIC JOINT FITS (100 TeV PIVOT, MULTI-START) ===")
    th_fast = np.geomspace(0.3, 10.0, 18)
    ze_fast = np.concatenate([np.linspace(a, b, 4, endpoint=False) + (b - a) / 8.0 for (a, b) in HAWC24_TABLE6["quadrant_zeta_deg"]])

    th_hi = np.geomspace(0.3, 10.0, 36)
    ze_hi = np.concatenate([np.linspace(a, b, 8, endpoint=False) + (b - a) / 16.0 for (a, b) in HAWC24_TABLE6["quadrant_zeta_deg"]])

    summary = {}
    for name in ["Geminga", "Monogem"]:
        halo_fast = PulsarHaloModel(name, B_uG=3.0, n_time=40, n_los=50)
        halo_fast.build_isotropic_template_bank(th_fast, [24e3, 100e3, 160e3], r_max_pc=500.0, n_D0=120)

        halo_hi = PulsarHaloModel(name, B_uG=3.0, n_time=100, n_los=130)
        halo_hi.build_isotropic_template_bank(th_hi, [24e3, 100e3, 160e3, 400e3], r_max_pc=500.0, n_D0=160)

        t5 = HAWC24_TABLE5[name]
        t6 = HAWC24_TABLE6[name]

        # 0) Properly fitted isotropic null baselines on all 11 HAWC data points
        print(f"\n  --- {name}: Fitted Isotropic Null Baselines (11 HAWC points) ---")
        def eval_iso_null(f_sup_100, delta_iso, use_juttner=False):
            D0_in = D1GeV_from_fpar100(f_sup_100, delta_iso)
            D_app_E = np.zeros(3)
            D0_100 = 0.0
            eta_u = 1.0
            for idx_e, Ee_TeV in enumerate([24.0, 100.0, 160.0]):
                prof = halo_hi.isotropic_profile_1e(th_hi, Ee_TeV * 1e3, D0_in, delta=delta_iso,
                                                    eta=1.0, r_max_pc=500.0, use_juttner=use_juttner)
                D0_f, DE_f, eta_f, _ = halo_hi.fit_isotropic_template_fast(th_hi, prof, Ee_TeV * 1e3)
                D_app_E[idx_e] = DE_f
                if idx_e == 1:
                    D0_100 = D0_f
                    eta_u = eta_f
            eta_opt = float(np.sum(eta_u * t6["eta"] / (t6["eta_err"] ** 2)) /
                            np.sum((eta_u / t6["eta_err"]) ** 2))
            sig5 = np.where(D_app_E >= t5["D_E"], t5["D_E_err_p"], t5["D_E_err_m"])
            c5 = float(np.sum(((D_app_E - t5["D_E"]) / sig5) ** 2))
            sig6 = np.where(D0_100 >= t6["D0_1GeV"], t6["D0_err_p"], t6["D0_err_m"])
            c6D = float(np.sum(((D0_100 - t6["D0_1GeV"]) / sig6) ** 2))
            c6e = float(np.sum(((eta_opt * eta_u - t6["eta"]) / t6["eta_err"]) ** 2))
            return {
                "f_sup_100": float(f_sup_100), "delta": float(delta_iso),
                "D0_1GeV_100TeV_equiv": float(D0_100), "D_app_E": D_app_E.tolist(),
                "eta_true": eta_opt, "use_juttner": bool(use_juttner),
                "chi2_T5": c5, "chi2_Q_D": c6D, "chi2_Q_eta": c6e, "chi2_total": c5 + c6D + c6e,
            }

        # Table 6 independent isotropic best fit (D0_T6, eta_T6) for decoupled separate-table baselines
        opt_qD = optimize.minimize_scalar(
            lambda lD: float(np.sum(((10.0**lD - t6["D0_1GeV"]) /
                                     np.where(10.0**lD >= t6["D0_1GeV"], t6["D0_err_p"], t6["D0_err_m"]))**2)),
            bounds=(25.0, 27.0), method="bounded"
        )
        c6D_sep = float(opt_qD.fun)
        D0_T6_sep = float(10.0 ** opt_qD.x)
        w_e6 = 1.0 / (t6["eta_err"] ** 2)
        eta_T6_sep = float(np.sum(t6["eta"] * w_e6) / np.sum(w_e6))
        c6e_sep = float(np.sum(((eta_T6_sep - t6["eta"]) / t6["eta_err"]) ** 2))

        iso_null = {}
        # Joint fixed delta = 1/3 (k=2: D0, eta) - diffusive and Juttner
        for tag_j, uj in [("joint_kolm_diff", False), ("joint_kolm_juttner", True)]:
            rj = optimize.minimize_scalar(lambda lf: eval_iso_null(10.0**lf, DELTA_GAL, uj)["chi2_total"],
                                          bounds=(-3.2, -2.0), method="bounded")
            iso_null[tag_j] = _attach_gof(eval_iso_null(10.0**rj.x, DELTA_GAL, uj), k_params=2)
            # Separate-table fixed delta = 1/3 (k=3: D0_T5, D0_T6, eta)
            rt5 = optimize.minimize_scalar(lambda lf: eval_iso_null(10.0**lf, DELTA_GAL, uj)["chi2_T5"],
                                           bounds=(-3.2, -2.0), method="bounded")
            r_t5_best = eval_iso_null(10.0**rt5.x, DELTA_GAL, uj)
            tag_s = "separate_kolm_diff" if not uj else "separate_kolm_juttner"
            iso_null[tag_s] = _attach_gof({
                "f_sup_100_T5": float(10.0**rt5.x), "delta": float(DELTA_GAL),
                "D0_T5": float(r_t5_best["D0_1GeV_100TeV_equiv"]), "D0_T6": D0_T6_sep,
                "eta_T6": eta_T6_sep, "use_juttner": bool(uj),
                "chi2_T5": r_t5_best["chi2_T5"], "chi2_Q_D": c6D_sep, "chi2_Q_eta": c6e_sep,
                "chi2_total": r_t5_best["chi2_T5"] + c6D_sep + c6e_sep,
            }, k_params=3)

        # Joint free delta (k=3: D100, delta, eta) - diffusive
        best_jf = (1e30, None)
        for lf0 in [-2.65, -2.55, -2.45]:
            for dp0 in [0.35, 0.55, 0.70]:
                rf = optimize.minimize(
                    lambda v: eval_iso_null(10.0**v[0], v[1], False)["chi2_total"] if (0.05 <= v[1] <= 1.5 and -3.5 <= v[0] <= -1.5) else 1e9,
                    np.array([lf0, dp0]), method="Nelder-Mead", options={"maxfev": 200}
                )
                if rf.fun < best_jf[0]:
                    best_jf = (rf.fun, rf.x)
        iso_null["joint_free_delta_diff"] = _attach_gof(
            eval_iso_null(10.0**best_jf[1][0], best_jf[1][1], False), k_params=3
        )

        # Separate-table free delta (k=4: D100_T5, delta, D0_T6, eta) - diffusive
        best_sf = (1e30, None)
        for lf0 in [-2.65, -2.50]:
            for dp0 in [0.40, 0.65]:
                rf = optimize.minimize(
                    lambda v: eval_iso_null(10.0**v[0], v[1], False)["chi2_T5"] if (0.05 <= v[1] <= 1.5 and -3.5 <= v[0] <= -1.5) else 1e9,
                    np.array([lf0, dp0]), method="Nelder-Mead", options={"maxfev": 200}
                )
                if rf.fun < best_sf[0]:
                    best_sf = (rf.fun, rf.x)
        r_sf_t5 = eval_iso_null(10.0**best_sf[1][0], best_sf[1][1], False)
        iso_null["separate_free_delta_diff"] = _attach_gof({
            "f_sup_100_T5": float(10.0**best_sf[1][0]), "delta": float(best_sf[1][1]),
            "D0_T6": D0_T6_sep, "eta_T6": eta_T6_sep, "use_juttner": False,
            "chi2_T5": r_sf_t5["chi2_T5"], "chi2_Q_D": c6D_sep, "chi2_Q_eta": c6e_sep,
            "chi2_total": r_sf_t5["chi2_T5"] + c6D_sep + c6e_sep,
        }, k_params=4)

        for k_iso, v_iso in iso_null.items():
            print(f"    {k_iso:26s} (k={v_iso['k_params']}, dof={v_iso['dof']}): chi2={v_iso['chi2_total']:5.2f} "
                  f"(T5={v_iso['chi2_T5']:4.2f}, QD={v_iso['chi2_Q_D']:5.2f}, Qe={v_iso['chi2_Q_eta']:5.2f}), p={v_iso['chi2_p_value']:.2e}", flush=True)

        def eval_core(halo_obj, th_arr, ze_arr, n_per_q, f_par_100, delta_par, M_A, phi_deg, chi_deg,
                      r_max_pc, use_bal, smooth_Lc_pc=0.0, full_diag=False, need_dampe=False,
                      enforce_dampe_ul=False):
            D_par_0 = D1GeV_from_fpar100(f_par_100, delta_par)
            D_app_E = np.zeros(3)
            D0_q = np.zeros(4)
            eta_q_unit = np.zeros(4)
            for idx, Ee_TeV in enumerate([24.0, 100.0, 160.0]):
                m2d = halo_obj.anisotropic_map_1e(th_arr, ze_arr, Ee_TeV * 1e3, D_par_0, delta_par,
                                                  M_A, phi_deg, chi_deg, r_max_pc=r_max_pc,
                                                  eta=1.0, use_ballistic_par=use_bal,
                                                  smooth_Lc_pc=smooth_Lc_pc)
                prof_avg = np.mean(m2d, axis=1)
                _, DE_f, _, _ = halo_obj.fit_isotropic_template_fast(th_arr, prof_avg, Ee_TeV * 1e3)
                D_app_E[idx] = DE_f
                if idx == 1:
                    for q in range(4):
                        prof_q = np.mean(m2d[:, n_per_q * q : n_per_q * (q + 1)], axis=1)
                        D0_qf, _, eta_qf, _ = halo_obj.fit_isotropic_template_fast(th_arr, prof_q, Ee_TeV * 1e3)
                        D0_q[q] = D0_qf
                        eta_q_unit[q] = eta_qf

            delta_app = float(np.polyfit(np.log([24.0, 100.0, 160.0]), np.log(D_app_E), 1)[0])
            eta_true_unc = float(np.sum(eta_q_unit * t6["eta"] / (t6["eta_err"] ** 2)) /
                                 np.sum((eta_q_unit / t6["eta_err"]) ** 2))
            E3J_unit = None
            if enforce_dampe_ul or need_dampe or full_diag:
                E3J_unit = halo_obj.earth_electron_flux_E3J(
                    LOCAL_ELECTRON_CEILING["E_GeV"], D_par_0, delta_par, M_A, phi_deg, eta=1.0
                )
            if enforce_dampe_ul:
                ul_unit = float(np.max(E3J_unit / LOCAL_ELECTRON_CEILING["E3J_1sig_UL_GeV2_m2_s_sr"]))
                if ul_unit > 0.0:
                    eta_true_opt = min(eta_true_unc, (1.0 - 1e-9) / ul_unit)
                else:
                    eta_true_opt = eta_true_unc
            else:
                eta_true_opt = eta_true_unc

            eta_q_pred = eta_true_opt * eta_q_unit
            sig_T5 = np.where(D_app_E >= t5["D_E"], t5["D_E_err_p"], t5["D_E_err_m"])
            chi2_T5 = float(np.sum(((D_app_E - t5["D_E"]) / sig_T5) ** 2))
            sig_Q = np.where(D0_q >= t6["D0_1GeV"], t6["D0_err_p"], t6["D0_err_m"])
            chi2_Q_D = float(np.sum(((D0_q - t6["D0_1GeV"]) / sig_Q) ** 2))
            chi2_Q_eta = float(np.sum(((eta_q_pred - t6["eta"]) / t6["eta_err"]) ** 2))

            res = {
                "f_par_100": float(f_par_100), "delta_par": float(delta_par), "M_A": float(M_A),
                "D_perp_100_over_DGal": float(f_par_100 * (M_A ** 4)),
                "phi_deg": float(phi_deg), "chi_deg": float(chi_deg),
                "r_max_pc": float(r_max_pc), "smooth_Lc_pc": float(smooth_Lc_pc),
                "use_bal": bool(use_bal),
                "D_app_E": D_app_E.tolist(), "delta_app": delta_app,
                "D0_q": D0_q.tolist(), "eta_q_pred": eta_q_pred.tolist(),
                "eta_true": eta_true_opt,
                "chi2_T5": chi2_T5, "chi2_Q_D": chi2_Q_D, "chi2_Q_eta": chi2_Q_eta,
                "chi2_total": chi2_T5 + chi2_Q_D + chi2_Q_eta,
            }
            if enforce_dampe_ul:
                res["eta_unconstrained"] = float(eta_true_unc)
            if E3J_unit is not None:
                E3J = eta_true_opt * E3J_unit
                ratios_mean = E3J / LOCAL_ELECTRON_CEILING["E3J_GeV2_m2_s_sr"]
                ratios_ul = E3J / LOCAL_ELECTRON_CEILING["E3J_1sig_UL_GeV2_m2_s_sr"]
                i_pk_m = int(np.argmax(ratios_mean))
                i_pk_ul = int(np.argmax(ratios_ul))
                res["dampe_max_ratio"] = float(ratios_mean[i_pk_m])
                res["dampe_max_ratio_1sig_ul"] = float(ratios_ul[i_pk_ul])
                res["dampe_peak_E_GeV"] = float(LOCAL_ELECTRON_CEILING["E_GeV"][i_pk_ul])
            if full_diag:
                if 400e3 in halo_obj._template_bank:
                    m400 = halo_obj.anisotropic_map_1e(th_arr, ze_arr, 400.0e3, D_par_0, delta_par,
                                                       M_A, phi_deg, chi_deg, r_max_pc=r_max_pc,
                                                       eta=1.0, use_ballistic_par=use_bal,
                                                       smooth_Lc_pc=smooth_Lc_pc)
                    _, DE_400, _, _ = halo_obj.fit_isotropic_template_fast(th_arr, np.mean(m400, axis=1), 400.0e3)
                    res["D400_app"] = float(DE_400)
                    res["delta_app_160_400"] = float(np.log(DE_400 / D_app_E[2]) / np.log(400.0 / 160.0))
                if name == "Geminga":
                    halo_x = PulsarHaloModel("Geminga", B_uG=3.0, n_time=60, n_los=80, Ec_TeV_override=200.0)
                    x_flux, b_eff = halo_x.xray_synchrotron_flux_0p23deg(
                        D_par_0, delta_par, M_A, phi_deg, chi_deg, r_max_pc, eta_true_opt, use_bal,
                        B0_uG=3.0, smooth_Lc_pc=smooth_Lc_pc
                    )
                    res["xray_0p9keV_3uG_Ec200"] = x_flux
                    res["xray_ratio_to_XMM_UL"] = x_flux / XMM24_GEMINGA["E2Phi_UL_0p9keV_erg_cm2_s"]
                    res["B_eff_3uG"] = b_eff
                    th_h = np.linspace(0.05, 3.2, 40)
                    th68_list = []
                    for Ee_h in [17e3, 42e3, 95e3]:
                        mh = halo_obj.anisotropic_map_1e(th_h, ze_arr, Ee_h, D_par_0, delta_par,
                                                         M_A, phi_deg, chi_deg, r_max_pc=r_max_pc,
                                                         eta=eta_true_opt, use_ballistic_par=use_bal,
                                                         smooth_Lc_pc=smooth_Lc_pc)
                        ph_avg = np.mean(mh, axis=1)
                        ph_sub = np.maximum(0.0, ph_avg - ph_avg[-1])
                        cum = np.cumsum(ph_sub * np.sin(np.deg2rad(th_h)))
                        th68_list.append(float(np.interp(0.68 * cum[-1], cum, th_h)) if cum[-1] > 0 else 0.0)
                    res["hess_theta68_deg"] = th68_list
            return res

        # 1) Direct test of Wu+2026 Table 1 best-fit solutions + L_c steepening demonstration
        if name == "Geminga":
            wu_cases = [
                ("Wu26_rmax100_diff", 1.0, 1/3, 0.23, 19.0, 174.0, 100.0, False, 0.0),
                ("Wu26_rmax100_bal",  1.0, 1/3, 0.23, 19.0, 174.0, 100.0, True,  0.0),
                ("Wu26_rmax200_diff", 1.0, 1/3, 0.23,  3.0, 195.0, 200.0, False, 0.0),
                ("Wu26_rmax200_bal",  1.0, 1/3, 0.23,  3.0, 195.0, 200.0, True,  0.0),
            ]
        else:
            wu_cases = [
                ("Wu26_rmax100_diff", 1.0, 1/3, 0.16, 29.0, 262.0, 100.0, False, 0.0),
                ("Wu26_rmax100_bal",  1.0, 1/3, 0.16, 29.0, 262.0, 100.0, True,  0.0),
                ("Wu26_rmax200_diff", 1.0, 1/3, 0.22, 11.0, 239.0, 200.0, False, 0.0),
                ("Wu26_rmax200_bal",  1.0, 1/3, 0.22, 11.0, 239.0, 200.0, True,  0.0),
            ]

        print(f"\n  --- {name}: Testing Wu+2026 Table 1 Solutions (k=1 fitted param: eta_true) ---")
        wu_out = {}
        for tag, fp, dp, ma, ph, ch, rm, ub, slc in wu_cases:
            r = _attach_gof(eval_core(halo_hi, th_hi, ze_hi, 8, fp, dp, ma, ph, ch, rm, ub, slc, full_diag=True), k_params=1)
            wu_out[tag] = r
            print(f"    {tag:20s}: delta_app={r['delta_app']:.3f} | chi2={r['chi2_total']:5.1f} "
                  f"(T5={r['chi2_T5']:5.1f}, QD={r['chi2_Q_D']:5.1f}, Qeta={r['chi2_Q_eta']:4.1f}) | "
                  f"eta={r['eta_true']:.3f}, DAMPE={r['dampe_max_ratio']:.2f}", flush=True)

        # 2) Clean finite-coherence-length L_c scan (multi-start across full 360 deg + mid/hi polish)
        print(f"  --- {name}: Finite-Coherence-Length L_c Scan (Multi-Start, bal=True) ---")
        lc_scan = {}
        for tag, rm, slc, dp_fix in [
            ("Kolm_Lc50_hard",        50.0,   0.0,  1/3),
            ("Kolm_Lc100_hard",      100.0,   0.0,  1/3),
            ("Kolm_Lc100_smooth",    500.0, 100.0,  1/3),
            ("Kolm_Lc200_hard",      200.0,   0.0,  1/3),
            ("Kolm_Lc500_inf",       500.0,   0.0,  1/3),
            ("FreeDelta_Lc100_hard", 100.0,   0.0,  None),
            ("FreeDelta_Lc200_hard", 200.0,   0.0,  None),
            ("FreeDelta_Lc500_inf",  500.0,   0.0,  None),
        ]:
            dp_grid = [dp_fix] if dp_fix is not None else [0.35, 0.65]
            cands = []
            for dp0 in dp_grid:
                for ma0 in [0.18, 0.23]:
                    for ph0 in [2.0, 7.0, 16.0]:
                        for ch0 in [60.0, 150.0, 210.0, 245.0, 270.0]:
                            r0 = eval_core(halo_fast, th_fast, ze_fast, 4, 1.0, dp0, ma0, ph0, ch0, rm, True, slc)
                            cands.append((r0["chi2_total"], dp0, ma0, ph0, ch0) if dp_fix is None else (r0["chi2_total"], ma0, ph0, ch0))
            cands.sort(key=lambda x: x[0])
            scales_lc = np.array([0.15, 0.03, 4.0, 25.0]) if dp_fix is None else np.array([0.03, 4.0, 25.0])
            starts = _select_diverse(cands, 3, scales_lc)

            def make_obj_lc(h_obj, th_a, ze_a, npq):
                def obj_lc(vec):
                    if dp_fix is None:
                        dp, ma, ph, ch = vec
                        if dp < 0.20 or dp > 1.20:
                            return 1e9
                    else:
                        dp = dp_fix
                        ma, ph, ch = vec
                    if ma < 0.08 or ma > 0.85 or ph < 0.5 or ph > 75.0:
                        return 1e9
                    return eval_core(h_obj, th_a, ze_a, npq, 1.0, dp, ma, ph, ch % 360.0, rm, True, slc)["chi2_total"]
                return obj_lc

            st_med = [0.08, 0.02, 1.5, 8.0] if dp_fix is None else [0.02, 1.5, 8.0]
            st_hi = [0.02, 0.006, 0.35, 1.5] if dp_fix is None else [0.006, 0.35, 1.5]
            obj_f = make_obj_lc(halo_fast, th_fast, ze_fast, 4)
            fast_opts = []
            for s in starts:
                x0 = np.array(s[1:], dtype=np.float64)
                op = optimize.minimize(obj_f, x0, method="Nelder-Mead",
                                       options={"initial_simplex": _make_simplex(x0, st_med), "maxfev": 160, "xatol": 1e-3, "fatol": 1e-2})
                fast_opts.append((op.fun, op.x))
            fast_opts.sort(key=lambda x: x[0])

            obj_h = make_obj_lc(halo_hi, th_hi, ze_hi, 8)
            oh = optimize.minimize(obj_h, fast_opts[0][1], method="Nelder-Mead",
                                   options={"initial_simplex": _make_simplex(fast_opts[0][1], st_hi), "maxfev": 30, "xatol": 5e-4, "fatol": 5e-3})
            v = oh.x
            dp = v[0] if dp_fix is None else dp_fix
            off = 1 if dp_fix is None else 0
            ma, ph, ch = v[off], v[off + 1], v[off + 2] % 360.0
            k_p = 5 if dp_fix is None else 4
            r_hi = _attach_gof(eval_core(halo_hi, th_hi, ze_hi, 8, 1.0, dp, ma, ph, ch, rm, True, slc, full_diag=True), k_params=k_p)
            lc_scan[tag] = r_hi
            hstr = f", HESS_th68={[round(x,2) for x in r_hi['hess_theta68_deg']]}, XMM={r_hi['xray_ratio_to_XMM_UL']:.2f}" if name == "Geminga" else ""
            print(f"    {tag:22s} (k={k_p}, dof={r_hi['dof']}): d_par={dp:.2f}, M_A={ma:.3f}, phi={ph:4.1f}°, chi={ch:5.1f}° | "
                  f"d_app={r_hi['delta_app']:.3f} | chi2={r_hi['chi2_total']:5.2f} "
                  f"(T5={r_hi['chi2_T5']:4.2f}, QD={r_hi['chi2_Q_D']:4.2f}, Qeta={r_hi['chi2_Q_eta']:4.2f}, p={r_hi['chi2_p_value']:.2e}) | "
                  f"eta={r_hi['eta_true']:.3f}, DAMPE={r_hi['dampe_max_ratio']:5.1f}{hstr}", flush=True)

        # 3) Single-domain (L_c > d) profile likelihood over f_par_100 (free delta_par + fixed Kolm check)
        # Strict DAMPE 2017 1-sigma UL <= 1 enforced via exact constrained eta_opt = min(eta_unc, 1/UL_1)
        # and boundary-aligned multi-start optimization along phi = phi_boundary(delta_par, M_A) + dphi.
        def fit_single_domain_point(f_par_val, dp_fix=None, prev_sol=None):
            eta_ref = 0.12 if name == "Geminga" else 0.08
            ma_phys = min(0.98, max(0.10, (0.0020 / f_par_val) ** 0.25))
            dp_grid = [dp_fix] if dp_fix is not None else [0.38, 0.65, 0.90, 1.12]
            ma_grid = sorted(set([min(0.99, max(0.085, ma_phys * m)) for m in [0.65, 0.85, 1.05, 1.25]]))
            cands = []
            for dp0 in dp_grid:
                for ma0 in ma_grid:
                    ph_b = halo_fast.find_dampe_phi_boundary(f_par_val, dp0, ma0, eta_ref=eta_ref)
                    dph_list = [-0.5, 0.0, 2.0, 15.0] if ph_b > 1.0 else [0.5, 5.0, 20.0, 45.0]
                    for dph0 in dph_list:
                        ph0 = min(85.0, max(0.5, ph_b + dph0))
                        dph_eff = ph0 - ph_b
                        for ch0 in [45.0, 135.0, 210.0, 245.0, 270.0, 315.0]:
                            r0 = eval_core(halo_fast, th_fast, ze_fast, 4, f_par_val, dp0, ma0, ph0, ch0,
                                           500.0, True, 0.0, enforce_dampe_ul=True)
                            c = r0["chi2_total"]
                            cands.append((c, dp0, ma0, dph_eff, ch0) if dp_fix is None else (c, ma0, dph_eff, ch0))
            cands.sort(key=lambda x: x[0])
            scales_sd = np.array([0.15, 0.04, 5.0, 25.0]) if dp_fix is None else np.array([0.04, 5.0, 25.0])
            starts = []
            if prev_sol is not None:
                dp_p, ma_p, ph_p, ch_p, fp_p = prev_sol
                ma_sc = min(0.99, max(0.085, ma_p * ((fp_p / f_par_val) ** 0.25)))
                dp_c = dp_p if dp_fix is None else dp_fix
                ph_b_c = halo_fast.find_dampe_phi_boundary(f_par_val, dp_c, ma_sc, eta_ref=eta_ref)
                dph_c = 0.0 if ph_b_c > 1.0 else max(0.0, min(84.5, ph_p - ph_b_c))
                starts.append((0.0, dp_c, ma_sc, dph_c, ch_p) if dp_fix is None else (0.0, ma_sc, dph_c, ch_p))
            for cand in _select_diverse(cands, 4, scales_sd):
                if len(starts) < 5:
                    starts.append(cand)

            def make_obj_sd_aligned(h_obj, th_a, ze_a, npq):
                def obj_sd(vec):
                    if dp_fix is None:
                        dp, ma, dph, ch = vec
                        if dp < 0.20 or dp > 1.20:
                            return 1e9
                    else:
                        dp = dp_fix
                        ma, dph, ch = vec
                    if ma < 0.08 or ma > 1.0:
                        return 1e9
                    ph = h_obj.find_dampe_phi_boundary(f_par_val, dp, ma, eta_ref=eta_ref) + dph
                    if ph < 0.5 or ph > 85.0:
                        return 1e9
                    return eval_core(h_obj, th_a, ze_a, npq, f_par_val, dp, ma, ph, ch % 360.0,
                                     500.0, True, 0.0, enforce_dampe_ul=True)["chi2_total"]
                return obj_sd

            def make_obj_sd_direct(h_obj, th_a, ze_a, npq):
                def obj_dir(vec):
                    if dp_fix is None:
                        dp, ma, ph, ch = vec
                        if dp < 0.20 or dp > 1.20:
                            return 1e9
                    else:
                        dp = dp_fix
                        ma, ph, ch = vec
                    if ma < 0.08 or ma > 1.0 or ph < 0.5 or ph > 85.0:
                        return 1e9
                    return eval_core(h_obj, th_a, ze_a, npq, f_par_val, dp, ma, ph, ch % 360.0,
                                     500.0, True, 0.0, enforce_dampe_ul=True)["chi2_total"]
                return obj_dir

            st_med = [0.08, 0.025, 1.5, 8.0] if dp_fix is None else [0.025, 1.5, 8.0]
            st_tight = [0.03, 0.010, 0.5, 3.0] if dp_fix is None else [0.010, 0.5, 3.0]
            st_hi = [0.02, 0.006, 0.35, 1.5] if dp_fix is None else [0.006, 0.35, 1.5]

            obj_f = make_obj_sd_aligned(halo_fast, th_fast, ze_fast, 4)
            fast_opts = []
            for s in starts:
                x0 = np.array(s[1:], dtype=np.float64)
                r1 = optimize.minimize(obj_f, x0, method="Nelder-Mead",
                                       options={"initial_simplex": _make_simplex(x0, st_med), "maxfev": 200, "xatol": 1e-3, "fatol": 1e-2})
                r2 = optimize.minimize(obj_f, r1.x, method="Nelder-Mead",
                                       options={"initial_simplex": _make_simplex(r1.x, st_tight), "maxfev": 140, "xatol": 5e-4, "fatol": 5e-3})
                best_x = r2.x if r2.fun < r1.fun else r1.x
                best_f = min(r1.fun, r2.fun)
                fast_opts.append((best_f, best_x))
            fast_opts.sort(key=lambda x: x[0])

            # Select up to 2 distinct promising fast optima for high-resolution polishing
            hi_starts = [fast_opts[0][1]]
            for f_val, x_val in fast_opts[1:]:
                if f_val < fast_opts[0][0] + 3.5:
                    diff = np.abs(x_val - hi_starts[0])
                    if not np.all(diff < (0.5 * scales_sd)):
                        hi_starts.append(x_val)
                        break

            obj_h_al = make_obj_sd_aligned(halo_hi, th_hi, ze_hi, 8)
            obj_h_dir = make_obj_sd_direct(halo_hi, th_hi, ze_hi, 8)
            best_hi = (1e30, None)
            for x_init in hi_starts:
                oh1 = optimize.minimize(obj_h_al, x_init, method="Nelder-Mead",
                                        options={"initial_simplex": _make_simplex(x_init, st_hi), "maxfev": 85, "xatol": 3e-4, "fatol": 3e-3})
                oh2 = optimize.minimize(obj_h_al, oh1.x, method="Nelder-Mead",
                                        options={"initial_simplex": _make_simplex(oh1.x, [0.4 * s for s in st_hi]), "maxfev": 55, "xatol": 2e-4, "fatol": 2e-3})
                v_al = oh2.x if oh2.fun < oh1.fun else oh1.x
                dp_al = v_al[0] if dp_fix is None else dp_fix
                off = 1 if dp_fix is None else 0
                ma_al, dph_al, ch_al = v_al[off], v_al[off + 1], v_al[off + 2] % 360.0
                ph_al = halo_hi.find_dampe_phi_boundary(f_par_val, dp_al, ma_al, eta_ref=eta_ref) + dph_al
                v_dir0 = np.array([dp_al, ma_al, ph_al, ch_al] if dp_fix is None else [ma_al, ph_al, ch_al], dtype=np.float64)
                st_dir = [0.008, 0.0025, 0.15, 0.6] if dp_fix is None else [0.0025, 0.15, 0.6]
                oh3 = optimize.minimize(obj_h_dir, v_dir0, method="Nelder-Mead",
                                        options={"initial_simplex": _make_simplex(v_dir0, st_dir), "maxfev": 40, "xatol": 1e-4, "fatol": 1e-3})
                if oh3.fun < min(oh1.fun, oh2.fun):
                    v_best = oh3.x
                    f_best = oh3.fun
                else:
                    v_best = v_dir0
                    f_best = min(oh1.fun, oh2.fun)
                if f_best < best_hi[0]:
                    best_hi = (f_best, v_best)

            v = best_hi[1]
            dp = v[0] if dp_fix is None else dp_fix
            off = 1 if dp_fix is None else 0
            ma, ph, ch = v[off], v[off + 1], v[off + 2] % 360.0
            k_p = 5 if dp_fix is None else 4
            r_hi = _attach_gof(
                eval_core(halo_hi, th_hi, ze_hi, 8, f_par_val, dp, ma, ph, ch, 500.0, True, 0.0,
                          full_diag=True, enforce_dampe_ul=True),
                k_params=k_p,
            )
            assert r_hi["dampe_max_ratio_1sig_ul"] <= 1.0 + 1e-12, (
                f"DAMPE 1-sigma UL violated: {r_hi['dampe_max_ratio_1sig_ul']}"
            )
            return r_hi

        print(f"  --- {name}: Single-Domain (L_c > d) Profile Likelihood over f_par_100 (DAMPE 2017 1sUL <= 1, k=5) ---")
        prof_scan = []
        prev_sd = None
        for f_par_val in [1.0, 0.3, 0.1, 0.05, 0.03, 0.01, 0.005, 0.0025]:
            r_hi = fit_single_domain_point(f_par_val, dp_fix=None, prev_sol=prev_sd)
            prev_sd = (r_hi["delta_par"], r_hi["M_A"], r_hi["phi_deg"], r_hi["chi_deg"], f_par_val)
            prof_scan.append(r_hi)
            print(f"    f_par_100={f_par_val:6.4f}: d_par={r_hi['delta_par']:.3f}, M_A={r_hi['M_A']:.3f}, D_perp/D_Gal={r_hi['D_perp_100_over_DGal']:.5f}, "
                  f"phi={r_hi['phi_deg']:4.1f}°, chi={r_hi['chi_deg']:5.1f}°, eta={r_hi['eta_true']:.3f} | chi2={r_hi['chi2_total']:5.2f} "
                  f"(T5={r_hi['chi2_T5']:4.2f}, QD={r_hi['chi2_Q_D']:4.2f}, Qeta={r_hi['chi2_Q_eta']:4.2f}, p={r_hi['chi2_p_value']:.2e}), "
                  f"DAMPE_mean={r_hi['dampe_max_ratio']:.3f} (1sUL={r_hi['dampe_max_ratio_1sig_ul']:.3f} @ {r_hi['dampe_peak_E_GeV']:.0f} GeV)", flush=True)

        print(f"  --- {name}: Single-Domain Fixed-Kolmogorov (delta_par = 1/3, DAMPE 1sUL <= 1, k=4) ---")
        prof_kolm = []
        prev_k = None
        for f_par_val in [1.0, 0.3, 0.1]:
            r_hi = fit_single_domain_point(f_par_val, dp_fix=DELTA_GAL, prev_sol=prev_k)
            prev_k = (r_hi["delta_par"], r_hi["M_A"], r_hi["phi_deg"], r_hi["chi_deg"], f_par_val)
            prof_kolm.append(r_hi)
            print(f"    f_par_100={f_par_val:6.4f} (dp=1/3): M_A={r_hi['M_A']:.3f}, D_perp/D_Gal={r_hi['D_perp_100_over_DGal']:.5f}, "
                  f"phi={r_hi['phi_deg']:4.1f}°, chi={r_hi['chi_deg']:5.1f}°, eta={r_hi['eta_true']:.3f} | chi2={r_hi['chi2_total']:5.2f} "
                  f"(T5={r_hi['chi2_T5']:4.2f}, QD={r_hi['chi2_Q_D']:4.2f}, Qeta={r_hi['chi2_Q_eta']:4.2f}, p={r_hi['chi2_p_value']:.2e}), "
                  f"DAMPE_1sUL={r_hi['dampe_max_ratio_1sig_ul']:.3f}", flush=True)

        summary[name] = {
            "isotropic_null": iso_null,
            "wu26_check": wu_out,
            "lc_scan": lc_scan,
            "single_domain_fpar_profile": prof_scan,
            "single_domain_kolm_profile": prof_kolm,
        }

    # 4) 4-level resolution convergence table (including 1 resolution BEYOND production!)
    print("\n=== MODULE 1 RESOLUTION CONVERGENCE TABLE (Geminga Kolm_Lc100_hard) ===")
    p_ref = summary["Geminga"]["lc_scan"]["Kolm_Lc100_hard"]
    D_par_0_ref = D1GeV_from_fpar100(p_ref["f_par_100"], p_ref["delta_par"])
    conv_m1 = []
    for (nt, nlos, nth, nze_q) in [(40, 50, 18, 4), (80, 100, 28, 6), (100, 130, 36, 8), (150, 200, 50, 12)]:
        h_c = PulsarHaloModel("Geminga", B_uG=3.0, n_time=nt, n_los=nlos)
        th_c = np.geomspace(0.3, 10.0, nth)
        ze_c = np.concatenate([np.linspace(a, b, nze_q, endpoint=False) + (b - a) / (2.0 * nze_q) for (a, b) in HAWC24_TABLE6["quadrant_zeta_deg"]])
        h_c.build_isotropic_template_bank(th_c, [24e3, 100e3, 160e3], r_max_pc=500.0, n_D0=160)
        D_app_c = []
        D0_qc = []
        for idx, Ee_TeV in enumerate([24.0, 100.0, 160.0]):
            m2d = h_c.anisotropic_map_1e(th_c, ze_c, Ee_TeV * 1e3, D_par_0_ref, p_ref["delta_par"],
                                         p_ref["M_A"], p_ref["phi_deg"], p_ref["chi_deg"], r_max_pc=100.0, eta=1.0, use_ballistic_par=True)
            _, DE_f, _, _ = h_c.fit_isotropic_template_fast(th_c, np.mean(m2d, axis=1), Ee_TeV * 1e3)
            D_app_c.append(DE_f)
            if idx == 1:
                for q in range(4):
                    D0_qf, _, _, _ = h_c.fit_isotropic_template_fast(th_c, np.mean(m2d[:, nze_q*q:nze_q*(q+1)], axis=1), Ee_TeV * 1e3)
                    D0_qc.append(D0_qf)
        d_c = float(np.polyfit(np.log([24.0, 100.0, 160.0]), np.log(D_app_c), 1)[0])
        rec = {"n_time": nt, "n_los": nlos, "n_theta": nth, "n_zeta_per_q": nze_q,
               "D100_app": float(D_app_c[1]), "delta_app": d_c, "D0_Q3": float(D0_qc[2])}
        conv_m1.append(rec)
        print(f"  (nt={nt:3d}, nlos={nlos:3d}, nth={nth:2d}, nze/q={nze_q:2d}): D100={D_app_c[1]:.4e}, delta={d_c:.4f}, D0_Q3={D0_qc[2]:.4e}")
    summary["convergence"] = conv_m1
    return summary


if __name__ == "__main__":
    t0 = time.time()
    ver = run_module1_verifications()
    rec = analyze_isotropic_ballistic_recchia()
    ani = analyze_anisotropic_joint()
    print(f"\nModule 1 completed in {time.time() - t0:.1f} s")
    from pathlib import Path
    Path(".tmp").mkdir(exist_ok=True)
    with open(".tmp/module1_final.json", "w") as f:
        json.dump({"verifications": ver, "recchia": rec, "anisotropic": ani}, f, indent=2)
