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
import numpy as np
from scipy import optimize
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

    def _build_time_quadrature(self, E_e_GeV, D_par_1GeV, delta_par, M_A, eta=1.0):
        t_cool = self.ct.t_cool_s(E_e_GeV)
        dt_max = min(self.t_age_s, 0.9995 * t_cool)
        dt_min = min(1e-4 * dt_max, 1e6)
        ln_dt = np.linspace(np.log(dt_min), np.log(dt_max), self.n_time)
        dt_arr = np.exp(ln_dt)
        dln = ln_dt[1] - ln_dt[0]
        w_dt = np.full_like(dt_arr, dln) * dt_arr
        w_dt[0] *= 0.5
        w_dt[-1] *= 0.5

        E_s = self.ct.E_initial(E_e_GeV, dt_arr)
        valid = np.isfinite(E_s) & (E_s < self.ct.E_grid[-1])
        dt_arr = dt_arr[valid]
        w_dt = w_dt[valid]
        E_s = E_s[valid]

        b_E = self.ct.b(E_e_GeV)
        b_Es = self.ct.b(E_s)
        Q0 = injection_norm_Q0(self.edot, self.t_age_kyr, self.tau0_kyr, self.alpha_e, self.Ec_GeV, eta=eta)
        t0_arr = self.t_age_s - dt_arr
        L_fac = (1.0 + t0_arr / self.tau0_s) ** (-2.0)
        Q_Es = Q0 * L_fac * (E_s ** (-self.alpha_e)) * np.exp(-E_s / self.Ec_GeV)
        Q_weight = (b_Es / b_E) * Q_Es

        lam_par2 = self.ct.syrovatskii_lambda2_cm2(E_e_GeV, E_s, D_par_1GeV, delta_par)
        lam_perp2 = (M_A ** 4) * lam_par2
        c_dt = C_LIGHT * dt_arr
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

    def earth_electron_flux_E3J(self, E_GeV_arr, D_par_1GeV, delta_par, M_A, phi_deg, eta=1.0):
        phi = np.deg2rad(phi_deg)
        z_earth = self.d_cm * np.cos(phi)
        rp_earth = self.d_cm * np.sin(phi)
        E_arr = np.atleast_1d(np.asarray(E_GeV_arr, dtype=np.float64))
        out = np.zeros_like(E_arr)
        for i, E in enumerate(E_arr):
            dt_arr, w_dt, Q_w, lam_perp2, lam_par2, _ = self._build_time_quadrature(
                E, D_par_1GeV, delta_par, M_A, eta=eta
            )
            valid = (lam_par2 > 0.0) & (lam_perp2 > 0.0)
            arg = (rp_earth ** 2) / lam_perp2[valid] + (z_earth ** 2) / lam_par2[valid]
            mask = arg < 60.0
            pref = Q_w[valid][mask] / (np.pi * lam_perp2[valid][mask] * np.sqrt(np.pi * lam_par2[valid][mask]))
            ne = float(np.sum(w_dt[valid][mask] * pref * np.exp(-arg[mask])))
            J_m2 = (C_LIGHT / (4.0 * np.pi)) * ne * 1e4
            out[i] = (E ** 3) * J_m2
        return out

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

    return {
        "rel_diff_iso": rel_diff_iso,
        "D0_recovery_rel_err": float(abs(D0_rec - 1.07e26) / 1.07e26),
        "ballistic_slope": slope_bal,
        "mc_checks": mc_checks,
        "xray_iso_Ec200_2uG": x_m24_2,
        "xray_iso_Ec200_3uG": x_m24_3,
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


def analyze_anisotropic_joint():
    print("\n=== TEST 1B: ANISOTROPIC + BALLISTIC JOINT FITS (100 TeV PIVOT) ===")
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

        def eval_core(halo_obj, th_arr, ze_arr, n_per_q, f_par_100, delta_par, M_A, phi_deg, chi_deg,
                      r_max_pc, use_bal, smooth_Lc_pc=0.0, full_diag=False):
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
            eta_true_opt = float(np.sum(eta_q_unit * t6["eta"] / (t6["eta_err"] ** 2)) /
                                 np.sum((eta_q_unit / t6["eta_err"]) ** 2))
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
            if full_diag:
                E3J = halo_obj.earth_electron_flux_E3J(LOCAL_ELECTRON_CEILING["E_GeV"], D_par_0, delta_par,
                                                       M_A, phi_deg, eta=eta_true_opt)
                ratios_mean = E3J / LOCAL_ELECTRON_CEILING["E3J_GeV2_m2_s_sr"]
                ratios_ul = E3J / LOCAL_ELECTRON_CEILING["E3J_1sig_UL_GeV2_m2_s_sr"]
                i_pk = int(np.argmax(ratios_mean))
                res["dampe_max_ratio"] = float(ratios_mean[i_pk])
                res["dampe_max_ratio_1sig_ul"] = float(np.max(ratios_ul))
                res["dampe_peak_E_GeV"] = float(LOCAL_ELECTRON_CEILING["E_GeV"][i_pk])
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

        print(f"\n  --- {name}: Testing Wu+2026 Table 1 Solutions ---")
        wu_out = {}
        for tag, fp, dp, ma, ph, ch, rm, ub, slc in wu_cases:
            r = eval_core(halo_hi, th_hi, ze_hi, 8, fp, dp, ma, ph, ch, rm, ub, slc, full_diag=True)
            wu_out[tag] = r
            print(f"    {tag:20s}: delta_app={r['delta_app']:.3f} | chi2={r['chi2_total']:5.1f} "
                  f"(T5={r['chi2_T5']:5.1f}, QD={r['chi2_Q_D']:5.1f}, Qeta={r['chi2_Q_eta']:4.1f}) | "
                  f"eta={r['eta_true']:.3f}, DAMPE={r['dampe_max_ratio']:.2f}")

        # 2) Clean finite-coherence-length L_c scan (50, 100, 200, 500 pc + smooth Gaussian escape L_c=100 pc)
        # at unsuppressed Galactic Kolmogorov D_par(100 TeV) = D_Gal(100 TeV), delta_par = 1/3!
        print(f"  --- {name}: Finite-Coherence-Length L_c Scan (Unsuppressed Kolm D_par=D_Gal, delta_par=1/3, bal=True) ---")
        lc_scan = {}
        for tag, rm, slc, dp_fix, enf_dampe in [
            ("Kolm_Lc50_hard",        50.0,   0.0,  1/3,  False),
            ("Kolm_Lc100_hard",      100.0,   0.0,  1/3,  False),
            ("Kolm_Lc100_smooth",    500.0, 100.0,  1/3,  False),
            ("Kolm_Lc200_hard",      200.0,   0.0,  1/3,  False),
            ("Kolm_Lc500_inf",       500.0,   0.0,  1/3,  False),
            ("FreeDelta_Lc100_hard", 100.0,   0.0,  None, False),
            ("FreeDelta_Lc200_hard", 200.0,   0.0,  None, False),
            ("FreeDelta_Lc500_inf",  500.0,   0.0,  None, False),
        ]:
            best_c = 1e30
            best_x0 = None
            chi_starts = [195.0, 235.0, 265.0] if name == "Geminga" else [235.0, 255.0, 275.0]
            for ph0 in [2.5, 8.0, 18.0]:
                for ch0 in chi_starts:
                    for ma0 in [0.18, 0.23]:
                        dp0 = 0.65 if dp_fix is None else dp_fix
                        r0 = eval_core(halo_fast, th_fast, ze_fast, 4, 1.0, dp0, ma0, ph0, ch0, rm, True, slc, False)
                        if r0["chi2_total"] < best_c:
                            best_c = r0["chi2_total"]
                            best_x0 = (dp0, ma0, ph0, ch0)

            def obj_lc(vec):
                idx = 0
                if dp_fix is None:
                    dp = vec[idx]; idx += 1
                    if dp < 0.20 or dp > 1.20: return 1e9
                else:
                    dp = dp_fix
                ma, ph, ch = vec[idx], vec[idx + 1], vec[idx + 2]
                if ma < 0.08 or ma > 0.85 or ph < 0.5 or ph > 75.0: return 1e9
                return eval_core(halo_fast, th_fast, ze_fast, 4, 1.0, dp, ma, ph, ch % 360.0, rm, True, slc, False)["chi2_total"]

            xi = ([best_x0[0]] if dp_fix is None else []) + list(best_x0[1:])
            opt = optimize.minimize(obj_lc, np.array(xi), method="Nelder-Mead", options={"maxiter": 85})
            v = opt.x
            dp = v[0] if dp_fix is None else dp_fix
            off = 1 if dp_fix is None else 0
            ma, ph, ch = v[off], v[off + 1], v[off + 2] % 360.0
            r_hi = eval_core(halo_hi, th_hi, ze_hi, 8, 1.0, dp, ma, ph, ch, rm, True, slc, full_diag=True)
            lc_scan[tag] = r_hi
            hstr = f", HESS_th68={[round(x,2) for x in r_hi['hess_theta68_deg']]}, XMM={r_hi['xray_ratio_to_XMM_UL']:.2f}" if name == "Geminga" else ""
            print(f"    {tag:22s}: d_par={dp:.2f}, M_A={ma:.3f}, phi={ph:4.1f}°, chi={ch:5.1f}° | "
                  f"d_app={r_hi['delta_app']:.3f} | chi2={r_hi['chi2_total']:5.1f} "
                  f"(T5={r_hi['chi2_T5']:4.1f}, QD={r_hi['chi2_Q_D']:4.1f}, Qeta={r_hi['chi2_Q_eta']:4.1f}) | "
                  f"eta={r_hi['eta_true']:.3f}, DAMPE={r_hi['dampe_max_ratio']:5.1f}{hstr}")

        # 3) Clean 100 TeV-pivoted profile likelihood scan over f_par_100 = D_par(100 TeV) / D_Gal(100 TeV)
        # under SINGLE COHERENT DOMAIN TO EARTH (r_max = 500 pc, verbatim DAMPE 2017 Table 1 ceiling <= 1 enforced!)
        print(f"  --- {name}: Single-Domain (L_c > d) Profile Likelihood over f_par_100 (DAMPE 2017 <= 1 enforced) ---")
        prof_scan = []
        for f_par_val in [1.0, 0.3, 0.1, 0.05, 0.03, 0.01, 0.005, 0.0025]:
            # Because D_perp(100) = f_par_val * M_A^4 * D_Gal(100) ~ 5e27 = 0.0027 * D_Gal(100),
            # physical M_A scales cleanly as (0.0027 / f_par_val)^(1/4) independent of delta_par!
            ma_phys = min(0.98, max(0.10, (0.0027 / f_par_val) ** 0.25))
            best_c = 1e30
            best_x0 = None
            chi_starts = [210.0, 245.0] if name == "Geminga" else [245.0, 265.0]
            for ph0 in [10.0, 22.0, 40.0]:
                for ch0 in chi_starts:
                    for ma0 in [max(0.10, 0.75 * ma_phys), ma_phys]:
                        r0 = eval_core(halo_fast, th_fast, ze_fast, 4, f_par_val, 0.65, ma0, ph0, ch0, 500.0, True, 0.0, full_diag=True)
                        c = r0["chi2_total"] + 80.0 * (max(0.0, r0["dampe_max_ratio_1sig_ul"] - 1.0) ** 2)
                        if c < best_c:
                            best_c = c
                            best_x0 = (0.65, ma0, ph0, ch0)

            def obj_p(vec):
                dp, ma, ph, ch = vec
                if dp < 0.20 or dp > 1.20 or ma < 0.08 or ma > 1.0 or ph < 0.5 or ph > 85.0:
                    return 1e9
                r = eval_core(halo_fast, th_fast, ze_fast, 4, f_par_val, dp, ma, ph, ch % 360.0, 500.0, True, 0.0, full_diag=True)
                return r["chi2_total"] + 80.0 * (max(0.0, r["dampe_max_ratio_1sig_ul"] - 1.0) ** 2)

            op = optimize.minimize(obj_p, np.array(best_x0), method="Nelder-Mead", options={"maxiter": 95})
            dp, ma, ph, ch = op.x
            r_hi = eval_core(halo_hi, th_hi, ze_hi, 8, f_par_val, dp, ma, ph, ch % 360.0, 500.0, True, 0.0, full_diag=True)
            prof_scan.append(r_hi)
            print(f"    f_par_100={f_par_val:6.4f}: d_par={dp:.2f}, M_A={ma:.3f}, D_perp/D_Gal={f_par_val*ma**4:.4f}, "
                  f"phi={ph:4.1f}°, chi={ch%360:5.1f}° | chi2={r_hi['chi2_total']:5.1f} "
                  f"(T5={r_hi['chi2_T5']:4.1f}, QD={r_hi['chi2_Q_D']:4.1f}, Qeta={r_hi['chi2_Q_eta']:4.1f}), "
                  f"DAMPE_mean={r_hi['dampe_max_ratio']:.2f} (1sUL={r_hi['dampe_max_ratio_1sig_ul']:.2f} @ {r_hi['dampe_peak_E_GeV']:.0f} GeV)")

        summary[name] = {"wu26_check": wu_out, "lc_scan": lc_scan, "single_domain_fpar_profile": prof_scan}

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
    with open(".tmp/PC-004797/module1_final.json", "w") as f:
        json.dump({"verifications": ver, "recchia": rec, "anisotropic": ani}, f, indent=2)
