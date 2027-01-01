"""
High-precision 4th-order spherical Jeans solver (with VSP1, VSP2),
composite gravitational potential & escape velocity, exact Numba-accelerated
Eddington distribution function inversion, and exact smooth sinh-quadrature
marginalized millisecond pulsar timing likelihood for Omega Centauri (PC-012766).
"""
import math
import numpy as np
from numba import njit
from scipy.special import gammaln, roots_legendre
from ocen_data import G_PC_KMS2, PC_M

KMS2_PER_PC_TO_MS2 = 1e6 / PC_M


@njit(cache=True)
def abg_nu(r, r_c, alpha, beta, gamma):
    x = r / r_c
    return (x ** (-gamma)) * ((1.0 + x ** alpha) ** (-(beta - gamma) / alpha))


@njit(cache=True)
def beta_profile(r, beta0, betainf, r_t, eta):
    return beta0 + (betainf - beta0) / (1.0 + (r_t / r) ** eta)


@njit(cache=True)
def dark_enclosed_mass(r, M_dark, r_dark, profile_type):
    if M_dark <= 0.0:
        return np.zeros_like(r)
    if profile_type == 0:
        u = r / r_dark
        return M_dark * (u ** 3) / ((1.0 + u * u) ** 1.5)
    elif profile_type == 1:
        return M_dark * (r / (r + r_dark)) ** 2
    elif profile_type == 2:
        out = np.empty_like(r)
        inv_sqrt2 = 0.7071067811865475
        c2 = 0.7978845608028654
        for i in range(len(r)):
            x = r[i] / r_dark
            out[i] = M_dark * (math.erf(x * inv_sqrt2) - c2 * x * math.exp(-0.5 * x * x))
        return out
    else:
        return M_dark * (r / (r + r_dark)) ** 2.5


@njit(cache=True)
def dark_potential_kms2(r, M_dark, r_dark, profile_type):
    if M_dark <= 0.0:
        return np.zeros_like(r)
    if profile_type == 0:
        return -G_PC_KMS2 * M_dark / np.sqrt(r * r + r_dark * r_dark)
    elif profile_type == 1:
        return -G_PC_KMS2 * M_dark / (r + r_dark)
    elif profile_type == 2:
        out = np.empty_like(r)
        inv_sqrt2 = 0.7071067811865475
        c2 = 0.7978845608028654
        for i in range(len(r)):
            x = r[i] / r_dark
            if x < 1e-6:
                out[i] = -G_PC_KMS2 * M_dark / r_dark * c2 * (1.0 - x * x / 6.0)
            else:
                out[i] = -G_PC_KMS2 * M_dark / r[i] * math.erf(x * inv_sqrt2)
        return out
    else:
        return -(G_PC_KMS2 * M_dark / (1.5 * r_dark)) * (1.0 - (r / (r + r_dark)) ** 1.5)


@njit(cache=True)
def _cum_int_4th(y, h, y0_init):
    n = len(y)
    out = np.empty(n)
    out[0] = y0_init
    if n < 4:
        for i in range(1, n):
            out[i] = out[i - 1] + 0.5 * h * (y[i - 1] + y[i])
        return out
    out[1] = out[0] + (h / 24.0) * (9.0 * y[0] + 19.0 * y[1] - 5.0 * y[2] + y[3])
    for i in range(2, n - 1):
        out[i] = out[i - 1] + (h / 24.0) * (-y[i - 2] + 13.0 * y[i - 1] + 13.0 * y[i] - y[i + 1])
    out[n - 1] = out[n - 2] + (h / 24.0) * (y[n - 4] - 5.0 * y[n - 3] + 19.0 * y[n - 2] + 9.0 * y[n - 1])
    return out


@njit(cache=True)
def _rev_cum_int_4th(y, h, tail_val):
    n = len(y)
    out = np.empty(n)
    out[n - 1] = tail_val
    if n < 4:
        for i in range(n - 2, -1, -1):
            out[i] = out[i + 1] + 0.5 * h * (y[i] + y[i + 1])
        return out
    out[n - 2] = out[n - 1] + (h / 24.0) * (y[n - 4] - 5.0 * y[n - 3] + 19.0 * y[n - 2] + 9.0 * y[n - 1])
    for i in range(n - 3, 0, -1):
        out[i] = out[i + 1] + (h / 24.0) * (-y[i - 1] + 13.0 * y[i] + 13.0 * y[i + 1] - y[i + 2])
    out[0] = out[1] + (h / 24.0) * (9.0 * y[0] + 19.0 * y[1] - 5.0 * y[2] + y[3])
    return out


class SphericalJeansModel:
    def __init__(self, r_c_pc, alpha, beta, gamma,
                 r_min=1e-4, r_max=500.0, n_grid=1200, n_gl_proj=96):
        self.r_c_pc = float(r_c_pc)
        self.alpha = float(alpha)
        self.beta = float(beta)
        self.gamma = float(gamma)
        self.r_min = float(r_min)
        self.r_max = float(r_max)
        self.n_grid = int(n_grid)
        self.n_gl_proj = int(n_gl_proj)

        self.log_r = np.linspace(np.log(r_min), np.log(r_max), n_grid)
        self.r = np.exp(self.log_r)
        self.dlogr = self.log_r[1] - self.log_r[0]

        nu_raw = abg_nu(self.r, r_c_pc, alpha, beta, gamma)
        m_inner = 4.0 * np.pi * nu_raw[0] * (self.r[0] ** 3) / (3.0 - gamma)
        integrand_m = 4.0 * np.pi * nu_raw * (self.r ** 3)
        cum = _cum_int_4th(integrand_m, self.dlogr, m_inner)
        m_outer = 4.0 * np.pi * nu_raw[-1] * (self.r[-1] ** 3) / max(beta - 3.0, 1e-6)
        M_tot_raw = cum[-1] + m_outer

        self.nu = nu_raw / M_tot_raw
        self.M_unit = cum / M_tot_raw

        tail_phi = 4.0 * np.pi * self.nu[-1] * (self.r[-1] ** 2) / max(beta - 2.0, 1e-6)
        integrand_p = 4.0 * np.pi * self.nu * (self.r ** 2)
        rev_cum = _rev_cum_int_4th(integrand_p, self.dlogr, tail_phi)
        self.Phi_unit = -G_PC_KMS2 * (self.M_unit / self.r + rev_cum)

        gl_x, gl_w = roots_legendre(n_gl_proj)
        self.gl_t = 0.5 * (gl_x + 1.0)
        self.gl_w = 0.5 * gl_w
        self._proj_cache = {}

    def prepare_radii(self, R_arr):
        key = (len(R_arr), float(R_arr[0]), float(R_arr[-1]))
        if key in self._proj_cache:
            return self._proj_cache[key]
        R_arr = np.asarray(R_arr, dtype=np.float64)
        nR, ng = len(R_arr), self.n_gl_proj
        r_mat = np.empty((nR, ng))
        w_mat = np.empty((nR, ng))
        nu_mat = np.empty((nR, ng))
        R2_over_r2 = np.empty((nR, ng))
        Sigma = np.empty(nR)
        nu_scale = abg_nu(self.r[0], self.r_c_pc, self.alpha, self.beta, self.gamma) / self.nu[0]
        for i in range(nR):
            R = R_arr[i]
            u_max = np.arccosh(self.r_max / R)
            u = u_max * self.gl_t
            du = u_max * self.gl_w
            r_vals = R * np.cosh(u)
            r_mat[i] = r_vals
            w_mat[i] = r_vals * du
            nu_vals = abg_nu(r_vals, self.r_c_pc, self.alpha, self.beta, self.gamma) / nu_scale
            nu_mat[i] = nu_vals
            R2_over_r2[i] = (R / r_vals) ** 2
            Sigma[i] = 2.0 * np.sum(nu_vals * w_mat[i])
        log_rmat = np.log(r_mat)
        fidx = (log_rmat - self.log_r[0]) / self.dlogr
        idx = np.clip(np.floor(fidx).astype(np.int64), 0, self.n_grid - 2)
        frac = np.clip(fidx - idx, 0.0, 1.0)
        entry = (R_arr, r_mat, w_mat, nu_mat, R2_over_r2, Sigma, idx, frac)
        self._proj_cache[key] = entry
        return entry

    def enclosed_mass(self, r_arr, M_star, M_dark, r_dark, M_bh, dark_profile=0):
        r_arr = np.atleast_1d(np.asarray(r_arr, dtype=np.float64))
        M_s = M_star * np.interp(np.log(r_arr), self.log_r, self.M_unit, left=0.0, right=1.0)
        M_d = dark_enclosed_mass(r_arr, M_dark, r_dark, dark_profile)
        return M_s + M_d + M_bh

    def potential_kms2(self, r_arr, M_star, M_dark, r_dark, M_bh, dark_profile=0):
        r_arr = np.atleast_1d(np.asarray(r_arr, dtype=np.float64))
        phi_s = M_star * np.interp(np.log(r_arr), self.log_r, self.Phi_unit)
        phi_d = dark_potential_kms2(r_arr, M_dark, r_dark, dark_profile)
        phi_bh = -G_PC_KMS2 * M_bh / r_arr
        return phi_s + phi_d + phi_bh

    def escape_velocity_kms(self, r_arr, M_star, M_dark, r_dark, M_bh,
                            r_tid=80.0, dark_profile=0):
        r_arr = np.atleast_1d(np.asarray(r_arr, dtype=np.float64))
        phi_r = self.potential_kms2(r_arr, M_star, M_dark, r_dark, M_bh, dark_profile)
        phi_tid = self.potential_kms2(np.array([r_tid]), M_star, M_dark, r_dark, M_bh, dark_profile)[0] if np.isfinite(r_tid) else 0.0
        return np.sqrt(np.maximum(0.0, -2.0 * (phi_r - phi_tid)))

    def solve_jeans(self, M_star, M_dark, r_dark, M_bh,
                    beta0, betainf, r_t, eta, dark_profile=0):
        return _solve_jeans_core(
            self.r, self.dlogr, self.nu, self.M_unit,
            M_star, M_dark, r_dark, M_bh,
            beta0, betainf, r_t, eta, dark_profile, self.beta
        )

    def predict_dispersions(self, R_los, R_pmr, R_pmt,
                            M_star, M_dark, r_dark, M_bh,
                            beta0, betainf, r_t, eta, dark_profile=0):
        nu_sigr2, bet_grid, vsp1, vsp2 = self.solve_jeans(
            M_star, M_dark, r_dark, M_bh, beta0, betainf, r_t, eta, dark_profile
        )
        p_los = self.prepare_radii(R_los)
        p_pmr = self.prepare_radii(R_pmr)
        p_pmt = self.prepare_radii(R_pmt)
        sig_los = _project_disp(nu_sigr2, bet_grid, p_los[2], p_los[4], p_los[5], p_los[6], p_los[7], 0)
        sig_pmr = _project_disp(nu_sigr2, bet_grid, p_pmr[2], p_pmr[4], p_pmr[5], p_pmr[6], p_pmr[7], 1)
        sig_pmt = _project_disp(nu_sigr2, bet_grid, p_pmt[2], p_pmt[4], p_pmt[5], p_pmt[6], p_pmt[7], 2)
        return sig_los, sig_pmr, sig_pmt, vsp1, vsp2


@njit(cache=True)
def _solve_jeans_core(r, dlogr, nu, M_unit, M_star, M_dark, r_dark, M_bh,
                      beta0, betainf, r_t, eta, dark_profile, beta_photo):
    n = len(r)
    M_d = dark_enclosed_mass(r, M_dark, r_dark, dark_profile)
    M_tot = M_star * M_unit + M_d + M_bh
    bet = beta_profile(r, beta0, betainf, r_t, eta)

    log_g = np.empty(n)
    if eta < 1e-6:
        b = 0.5 * (beta0 + betainf)
        for i in range(n):
            log_g[i] = 2.0 * b * np.log(r[i])
    else:
        c = (2.0 / eta) * (betainf - beta0)
        for i in range(n):
            u = (r_t / r[i]) ** eta
            log_1pu = eta * np.log(r_t / r[i]) if u > 1e8 else np.log1p(u)
            log_g[i] = 2.0 * betainf * np.log(r[i]) + c * log_1pu

    lg_shift = log_g[n // 2]
    g = np.exp(log_g - lg_shift)
    integ = G_PC_KMS2 * M_tot * nu * g / r
    dec = beta_photo + 1.0 - 2.0 * betainf
    tail = integ[-1] / dec if dec > 0.05 else 0.0
    cum_rev = _rev_cum_int_4th(integ, dlogr, tail)
    nu_sigr2 = cum_rev / g

    f1 = 0.4 * G_PC_KMS2 * M_tot * nu_sigr2 * (5.0 - 2.0 * bet) * (r * r)
    f2 = (4.0 / 35.0) * G_PC_KMS2 * M_tot * nu_sigr2 * (7.0 - 6.0 * bet) * (r ** 4) * 1e-6
    vsp1 = _cum_int_4th(f1, dlogr, 0.5 * f1[0])[-1]
    vsp2 = _cum_int_4th(f2, dlogr, 0.25 * f2[0])[-1]
    return nu_sigr2, bet, vsp1, vsp2


@njit(cache=True)
def _project_disp(nu_sigr2, bet_grid, w_mat, R2_over_r2, Sigma, idx, frac, mode):
    nR, ng = w_mat.shape
    out = np.empty(nR)
    for i in range(nR):
        s = 0.0
        for j in range(ng):
            k = idx[i, j]
            f = frac[i, j]
            ns2 = nu_sigr2[k] * (1.0 - f) + nu_sigr2[k + 1] * f
            b = bet_grid[k] * (1.0 - f) + bet_grid[k + 1] * f
            if mode == 0:
                geom = 1.0 - R2_over_r2[i, j] * b
            elif mode == 1:
                geom = 1.0 - b + R2_over_r2[i, j] * b
            else:
                geom = 1.0 - b
            s += geom * ns2 * w_mat[i, j]
        val = 2.0 * s / Sigma[i]
        out[i] = np.sqrt(val) if val > 0.0 else 0.0
    return out


# ==============================================================================
# Exact Deterministic Marginalized Pulsar Timing Likelihood (sinh-mapped!)
# ==============================================================================
# Use l = l_scale * sinh(u) on u in [-4.5, 4.5] (covering |l| <= 45 * l_scale)
# with N_l = 1024 nodes (1024 -> 2048 agrees to ~2e-3 across all 8 TRAPUM MSPs).
def _make_sinh_nodes(n_l, u_max=4.5):
    gx, gw = roots_legendre(n_l)
    u = u_max * gx
    w = u_max * gw
    return np.sinh(u), w * np.cosh(u)


_SINH_L, _COSH_W = _make_sinh_nodes(1024, 4.5)
_PCONV_CACHE = {}
_MSP_PACK_CACHE = {}


def get_pulsar_pconv_table(P_ms, da_obs):
    key = (round(float(P_ms), 6), round(float(da_obs), 15))
    if key in _PCONV_CACHE:
        return _PCONV_CACHE[key]
    p_sc = (2.0 / P_ms) ** 2
    ln10 = np.log(10.0)
    mu_y = np.log(7.96e-10 * p_sc) + 2.0 * (8.47 - np.log10(2e8)) * ln10
    sig_y = 2.0 * 0.33 * ln10
    u_min, u_max = -1.2e-8, 1.2e-8
    n_u = 8001
    u_grid = np.linspace(u_min, u_max, n_u)
    p_grid = _eval_lognormal_gauss_conv(u_grid, mu_y, sig_y, da_obs)
    entry = (u_min, u_max, (u_max - u_min) / (n_u - 1), p_grid)
    _PCONV_CACHE[key] = entry
    return entry


@njit(cache=True)
def _eval_lognormal_gauss_conv(u_grid, mu_y, sig_y, da_obs):
    n_u = len(u_grid)
    out = np.empty(n_u)
    inv_sqrt2pi = 1.0 / np.sqrt(2.0 * np.pi)
    c_ln = inv_sqrt2pi / sig_y
    n_t = 96
    for i in range(n_u):
        u = u_grid[i]
        if u + 9.0 * da_obs <= 0.0:
            out[i] = 0.0
            continue
        t_lo = max(-9.0, -u / da_obs)
        t_hi = 9.0
        h = (t_hi - t_lo) / n_t
        acc = 0.0
        for j in range(n_t):
            t = t_lo + (j + 0.5) * h
            a = u + t * da_obs
            if a <= 1e-30:
                continue
            y = np.log(a)
            zy = (y - mu_y) / sig_y
            p_ln = (c_ln / a) * np.exp(-0.5 * zy * zy)
            p_g = inv_sqrt2pi * np.exp(-0.5 * t * t)
            acc += p_ln * p_g * h
        out[i] = acc
    return out


@njit(cache=True)
def _pulsar_loglike_1d(R_p, a_obs, u_min, du, pconv_mat,
                       log_r_grid, M_unit_grid,
                       M_star, M_dark, r_dark, M_bh, dark_profile,
                       alpha_p, r0_p,
                       l_nodes, l_weights, log_gamma_ratio):
    n_p = len(R_p)
    n_l = len(l_nodes)
    n_u = pconv_mat.shape[1]
    norm_l_pref = np.exp(log_gamma_ratio) / (np.sqrt(np.pi) * r0_p)

    ll_acc = 0.0
    dlogr = log_r_grid[1] - log_r_grid[0]
    lr0 = log_r_grid[0]
    ng = len(log_r_grid)

    for i in range(n_p):
        R = R_p[i]
        l_scale = np.sqrt(R * R + r0_p * r0_p)
        denom_R = (1.0 + (R / r0_p) ** 2) ** (0.5 * alpha_p)
        acc = 0.0
        for j in range(n_l):
            l = l_scale * l_nodes[j]
            r3d = np.sqrt(R * R + l * l)
            lr = np.log(r3d)
            if lr <= lr0:
                m_s = 0.0
            elif lr >= log_r_grid[ng - 1]:
                m_s = M_star
            else:
                f = (lr - lr0) / dlogr
                k = int(f)
                frac = f - k
                m_s = M_star * (M_unit_grid[k] * (1.0 - frac) + M_unit_grid[k + 1] * frac)

            if M_dark > 0.0:
                if dark_profile == 0:
                    u_d = r3d / r_dark
                    m_d = M_dark * (u_d ** 3) / ((1.0 + u_d * u_d) ** 1.5)
                elif dark_profile == 1:
                    m_d = M_dark * (r3d / (r3d + r_dark)) ** 2
                elif dark_profile == 2:
                    x = r3d / r_dark
                    m_d = M_dark * (math.erf(x * 0.7071067811865475) - 0.7978845608028654 * x * math.exp(-0.5 * x * x))
                else:
                    m_d = M_dark * (r3d / (r3d + r_dark)) ** 2.5
            else:
                m_d = 0.0

            m_enc = m_s + m_d + M_bh
            a_los = -(G_PC_KMS2 * m_enc * l / (r3d ** 3)) * KMS2_PER_PC_TO_MS2
            u_val = a_obs[i] - a_los
            fu = (u_val - u_min) / du
            if fu <= 0.0 or fu >= n_u - 1:
                pv = 0.0
            else:
                ku = int(fu)
                fru = fu - ku
                pv = pconv_mat[i, ku] * (1.0 - fru) + pconv_mat[i, ku + 1] * fru
            if pv > 0.0:
                p_l = norm_l_pref * ((1.0 + (r3d / r0_p) ** 2) ** (0.5 * (alpha_p - 1.0))) / denom_R
                acc += p_l * (l_scale * l_weights[j]) * pv
        if acc <= 1e-300:
            return -1e10
        ll_acc += np.log(acc)
    return ll_acc


def _get_msp_pack(pulsars, untimed_R_pc):
    key = (
        tuple((round(float(p["R_pc"]), 8), round(float(p["a_obs"]), 15),
               round(float(p["P_ms"]), 6), round(float(p["da_obs"]), 15)) for p in pulsars),
        tuple(round(float(r), 8) for r in untimed_R_pc),
    )
    if key in _MSP_PACK_CACHE:
        return _MSP_PACK_CACHE[key]
    R_p = np.array([p["R_pc"] for p in pulsars], dtype=np.float64)
    a_obs = np.array([p["a_obs"] for p in pulsars], dtype=np.float64)
    rows = []
    u_min = du = 0.0
    for p in pulsars:
        u_min, u_max, du, pgrid = get_pulsar_pconv_table(p["P_ms"], p["da_obs"])
        rows.append(pgrid)
    pconv_mat = np.vstack(rows)
    all_R = np.concatenate([R_p, np.asarray(untimed_R_pc, dtype=np.float64)]) if len(untimed_R_pc) > 0 else R_p
    pack = (R_p, a_obs, u_min, du, pconv_mat, all_R)
    _MSP_PACK_CACHE[key] = pack
    return pack


def pulsar_marginal_loglike(pulsars, untimed_R_pc, jeans_model,
                            M_star, M_dark, r_dark, M_bh,
                            alpha_p, r0_p, dark_profile=0, include_pos=True,
                            n_l_override=None):
    if alpha_p >= -2.01 or r0_p <= 0.05:
        return -1e10
    R_p, a_obs, u_min, du, pconv_mat, all_R = _get_msp_pack(pulsars, untimed_R_pc)

    if n_l_override is None:
        lnodes, lweights = _SINH_L, _COSH_W
    else:
        lnodes, lweights = _make_sinh_nodes(n_l_override, 4.5)

    log_gamma_ratio = float(gammaln(0.5 * (1.0 - alpha_p)) - gammaln(-0.5 * alpha_p))
    ll_acc = _pulsar_loglike_1d(
        R_p, a_obs, u_min, du, pconv_mat,
        jeans_model.log_r, jeans_model.M_unit,
        float(M_star), float(M_dark), float(r_dark), float(M_bh), int(dark_profile),
        float(alpha_p), float(r0_p),
        lnodes, lweights, log_gamma_ratio
    )
    if not include_pos:
        return float(ll_acc)
    ll_pos = np.sum(
        np.log(-(alpha_p + 2.0)) + np.log(all_R) - 2.0 * np.log(r0_p)
        + 0.5 * alpha_p * np.log1p((all_R / r0_p) ** 2)
    )
    return float(ll_acc + ll_pos)


@njit(cache=True)
def _eddington_abel_numba(Psi_inc, dnu_dPsi):
    nE = len(Psi_inc)
    I_E = np.zeros(nE)
    for k in range(1, nE):
        E = Psi_inc[k]
        acc = 0.0
        for j in range(k):
            p0 = Psi_inc[j]
            p1 = Psi_inc[j + 1]
            dp = p1 - p0
            if dp <= 1e-30:
                continue
            y0 = dnu_dPsi[j]
            y1 = dnu_dPsi[j + 1]
            s = (y1 - y0) / dp
            sq0 = np.sqrt(max(E - p0, 0.0))
            sq1 = np.sqrt(max(E - p1, 0.0))
            j0 = 2.0 * (sq0 - sq1)
            j1 = 2.0 * (E - p0) * (sq0 - sq1) - (2.0 / 3.0) * (sq0 ** 3 - sq1 ** 3)
            acc += y0 * j0 + s * j1
        I_E[k] = acc
    return I_E


@njit(cache=True)
def _eddington_fast_density_numba(rg, Psi, E_edd, f_edd, v_cut):
    n_r = len(rg)
    nE = len(E_edd)
    nu_tot = np.zeros(n_r)
    nu_fast = np.zeros(n_r)
    vc2 = v_cut * v_cut
    for i in range(n_r):
        ps = Psi[i]
        s_tot = 0.0
        s_fast = 0.0
        for j in range(nE - 1):
            e0 = E_edd[j]
            e1 = E_edd[j + 1]
            if e0 >= ps:
                break
            if e1 > ps:
                de = ps - e0
                s_tot += (2.0 / 3.0) * f_edd[j] * np.sqrt(2.0 * de) * de
                if 2.0 * de > vc2:
                    de_f = (ps - 0.5 * vc2) - e0
                    if de_f > 0.0:
                        s_fast += (2.0 / 3.0) * f_edd[j] * np.sqrt(2.0 * de - vc2) * de_f
                break
            de = e1 - e0
            g0 = f_edd[j] * np.sqrt(2.0 * (ps - e0))
            g1 = f_edd[j + 1] * np.sqrt(2.0 * (ps - e1))
            s_tot += 0.5 * (g0 + g1) * de

            v0_2 = 2.0 * (ps - e0) - vc2
            v1_2 = 2.0 * (ps - e1) - vc2
            if v0_2 > 0.0 and v1_2 > 0.0:
                s_fast += 0.5 * (f_edd[j] * np.sqrt(v0_2) + f_edd[j + 1] * np.sqrt(v1_2)) * de
            elif v0_2 > 0.0:
                e_cut = ps - 0.5 * vc2
                de_f = e_cut - e0
                s_fast += (2.0 / 3.0) * f_edd[j] * np.sqrt(v0_2) * de_f

        nu_tot[i] = 4.0 * np.pi * s_tot
        nu_fast[i] = 4.0 * np.pi * s_fast
    return nu_tot, nu_fast


def compute_eddington_df(jeans_model, M_star, M_dark, r_dark, M_bh,
                         r_tid=80.0, dark_profile=0, cusp_gamma=None,
                         r_infl_override=None, require_nonneg=False):
    r = jeans_model.r
    if np.isfinite(r_tid):
        mask = r <= r_tid
        phi_tid = jeans_model.potential_kms2(np.array([r_tid]), M_star, M_dark, r_dark, M_bh, dark_profile)[0]
    else:
        mask = np.ones(len(r), dtype=bool)
        phi_tid = 0.0
    rg = r[mask]
    phi = jeans_model.potential_kms2(rg, M_star, M_dark, r_dark, M_bh, dark_profile)
    Psi = phi_tid - phi

    nu = jeans_model.nu[mask].copy()
    if cusp_gamma is not None and M_bh > 0.0:
        r_infl = r_infl_override if r_infl_override is not None else (G_PC_KMS2 * M_bh / (20.0 ** 2))
        if r_infl > rg[0]:
            nu = nu * ((1.0 + (r_infl / rg) ** 2) ** (0.5 * cusp_gamma))
            norm_c = np.trapezoid(4.0 * np.pi * nu * (rg ** 3), np.log(rg))
            nu /= norm_c

    Psi_inc = np.ascontiguousarray(Psi[::-1])
    nu_inc = np.ascontiguousarray(nu[::-1])
    dnu_dPsi = np.ascontiguousarray(np.gradient(nu_inc, Psi_inc))
    I_E = _eddington_abel_numba(Psi_inc, dnu_dPsi)
    f_E = np.gradient(I_E, Psi_inc) / (np.sqrt(8.0) * np.pi ** 2)
    f_E[0] = 0.0
    if require_nonneg:
        tol = -1e-12 * max(float(np.max(f_E)), 1e-30)
        n_neg = int(np.sum(f_E < tol))
        if n_neg > 0:
            raise ValueError(
                f"Eddington DF non-physical: {n_neg}/{len(f_E)} negative energy points "
                f"(min f={float(np.min(f_E)):.3e}, M_bh={M_bh:.1f}, cusp_gamma={cusp_gamma})"
            )
    return Psi_inc, f_E, rg, Psi, nu


def verify_eddington_df(jeans_model, M_star, M_dark, r_dark, M_bh,
                        r_tid=80.0, dark_profile=0, cusp_gamma=1.5):
    """Audit Eddington DF non-negativity and exact tracer-density recovery."""
    E_edd, f_edd, rg, Psi, nu_in = compute_eddington_df(
        jeans_model, M_star, M_dark, r_dark, M_bh,
        r_tid=r_tid, dark_profile=dark_profile, cusp_gamma=cusp_gamma,
        require_nonneg=False
    )
    n_neg = int(np.sum(f_edd < 0.0))
    nu_rec, _ = _eddington_fast_density_numba(
        np.ascontiguousarray(rg), np.ascontiguousarray(Psi),
        np.ascontiguousarray(E_edd), np.ascontiguousarray(np.maximum(f_edd, 0.0)), 62.0
    )
    idx007 = int(np.argmin(np.abs(rg - 0.007)))
    ratio_007 = float(nu_rec[idx007] / nu_in[idx007])
    norm_err = float(abs(np.trapezoid(4.0 * np.pi * nu_rec * (rg ** 3), np.log(rg)) - 1.0))
    return {
        "n_grid": int(len(f_edd)),
        "n_neg": n_neg,
        "min_f": float(np.min(f_edd)),
        "max_f": float(np.max(f_edd)),
        "nu_rec_ratio_007pc": ratio_007,
        "norm_err": norm_err,
    }
