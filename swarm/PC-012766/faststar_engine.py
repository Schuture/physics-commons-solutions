"""
Fast-moving central stars orbital inference engine for Omega Centauri (PC-012766):
1. Pure-Keplerian exact reproduction of Henault-Brunet+2026 (arXiv:2612.05975)
   with velocity selection conditioning P_F(M_bh, parallax).
2. Composite-potential exact phase-space marginalization relaxing "bound to IMBH alone"
   to "bound to Phi_tot(r) = Phi_*(r) + Phi_dark(r) - G M_bh / r" using the exact
   self-consistent Eddington DF f_Edd(E) with exact selected-state normalization N_fast_field.
3. Exact model-independent composite escape-velocity mass floor M_bh,min(M_dark, r_dark).
"""
import math
import numpy as np
from numba import njit
from scipy.special import roots_legendre, roots_hermite
from ocen_data import G_PC_KMS2, K_MU_V, ARCSEC_RAD, MAS_RAD, PC_M, YR_S

_KMS_TO_PC_YR = (1e3 * YR_S) / PC_M
_ACC_TO_MASYR2_PER_KPCINV = (_KMS_TO_PC_YR ** 2) / (1e3 * MAS_RAD)

_GH3_X, _GH3_W = roots_hermite(3)
_GH3_X = _GH3_X * np.sqrt(2.0)
_GH3_W = _GH3_W / np.sqrt(np.pi)

_GL_Z_X, _GL_Z_W = roots_legendre(48)
_GL_VZ_X, _GL_VZ_W = roots_legendre(48)


@njit(cache=True)
def _kepler_star_marginal_like(
    dx_as, dy_as, mu_x, dmu_x, mu_y, dmu_y, acc_x, dacc_x, acc_y, dacc_y,
    has_vlos, vlos_obs, dvlos_obs,
    M_bh, d_kpc, x0_as, y0_as,
    P_min_yr, P_max_yr, e_max,
    gh_x, gh_w, gl_z_x, gl_z_w, gl_vz_x, gl_vz_w,
    include_acc
):
    scale_as_pc = ARCSEC_RAD * d_kpc * 1e3
    rx = (dx_as - x0_as) * scale_as_pc
    ry = (dy_as - y0_as) * scale_as_pc
    R2 = rx * rx + ry * ry
    R = np.sqrt(R2)

    GM = G_PC_KMS2 * M_bh
    c_P = _KMS_TO_PC_YR / (2.0 * np.pi)
    a_min = (GM * (P_min_yr * c_P) ** 2) ** (1.0 / 3.0)
    a_max = (GM * (P_max_yr * c_P) ** 2) ** (1.0 / 3.0)
    eps_min = GM / (2.0 * a_max)
    eps_max = GM / (2.0 * a_min)

    pm_to_v = K_MU_V * d_kpc
    acc_conv = _ACC_TO_MASYR2_PER_KPCINV / d_kpc
    inv_sqrt2pi = 1.0 / np.sqrt(2.0 * np.pi)
    jac_d = (scale_as_pc * pm_to_v) ** 2

    total = 0.0
    n_gh, n_z, n_vz = len(gh_x), len(gl_z_x), len(gl_vz_x)

    for ix in range(n_gh):
        vx = (mu_x + dmu_x * gh_x[ix]) * pm_to_v
        wx = gh_w[ix]
        for iy in range(n_gh):
            vy = (mu_y + dmu_y * gh_x[iy]) * pm_to_v
            wxy = wx * gh_w[iy]
            v2d2 = vx * vx + vy * vy

            r_max_bound = GM / (0.5 * v2d2 + eps_min)
            if r_max_bound <= R:
                continue
            z_max = np.sqrt(r_max_bound * r_max_bound - R2)
            if z_max <= 0.0:
                continue

            z_lo = -z_max if has_vlos else 0.0
            z_hi = z_max
            z_sym_fac = 1.0 if has_vlos else 2.0
            z_mid = 0.5 * (z_lo + z_hi)
            z_half = 0.5 * (z_hi - z_lo)
            rv_2d = rx * vx + ry * vy

            int_z = 0.0
            for iz in range(n_z):
                z = z_mid + z_half * gl_z_x[iz]
                r2 = R2 + z * z
                r = np.sqrt(r2)
                r3 = r2 * r

                if include_acc:
                    ax_mod = (-GM * rx / r3) * acc_conv
                    ay_mod = (-GM * ry / r3) * acc_conv
                    chi2_a = ((acc_x - ax_mod) / dacc_x) ** 2 + ((acc_y - ay_mod) / dacc_y) ** 2
                    L_acc = np.exp(-0.5 * chi2_a)
                    if L_acc < 1e-300:
                        continue
                else:
                    L_acc = 1.0

                vz2_max = 2.0 * (GM / r - eps_min) - v2d2
                if vz2_max <= 0.0:
                    continue
                vz_lim = np.sqrt(vz2_max)
                if has_vlos:
                    lo_vz = max(-vz_lim, vlos_obs - 8.0 * dvlos_obs)
                    hi_vz = min(vz_lim, vlos_obs + 8.0 * dvlos_obs)
                    if hi_vz <= lo_vz:
                        continue
                else:
                    lo_vz, hi_vz = -vz_lim, vz_lim

                vz_mid = 0.5 * (lo_vz + hi_vz)
                vz_half = 0.5 * (hi_vz - lo_vz)
                int_vz = 0.0
                for iv in range(n_vz):
                    vz = vz_mid + vz_half * gl_vz_x[iv]
                    v2 = v2d2 + vz * vz
                    eps = GM / r - 0.5 * v2
                    if eps < eps_min or eps > eps_max:
                        continue
                    rv = rv_2d + z * vz
                    L2 = max(0.0, r2 * v2 - rv * rv)
                    e2 = 1.0 - 2.0 * eps * L2 / (GM * GM)
                    if e2 >= e_max * e_max:
                        continue
                    if has_vlos:
                        zv = (vz - vlos_obs) / dvlos_obs
                        w_v = inv_sqrt2pi / dvlos_obs * np.exp(-0.5 * zv * zv)
                    else:
                        w_v = 1.0
                    int_vz += gl_vz_w[iv] * w_v

                int_z += gl_z_w[iz] * L_acc * (vz_half * int_vz)

            total += wxy * (z_sym_fac * z_half * int_z)

    return total * jac_d / (GM * GM)


def compute_selection_PF_kepler(M_grid, v_cut=62.0,
                                P_min_yr=10.0, P_max_yr=5e5, e_max=0.99,
                                n_mc=400000, seed=42):
    rng = np.random.default_rng(seed)
    M_ref = 4.5e4
    GM = G_PC_KMS2 * M_ref
    c_P = _KMS_TO_PC_YR / (2.0 * np.pi)

    P = rng.uniform(P_min_yr, P_max_yr, size=n_mc)
    e = e_max * np.sqrt(rng.uniform(0.0, 1.0, size=n_mc))
    cos_i = rng.uniform(-1.0, 1.0, size=n_mc)
    omega = rng.uniform(0.0, 2.0 * np.pi, size=n_mc)
    M_anom = rng.uniform(0.0, 2.0 * np.pi, size=n_mc)

    E = M_anom + e * np.sin(M_anom)
    for _ in range(8):
        E -= (E - e * np.sin(E) - M_anom) / (1.0 - e * np.cos(E))

    a = (GM * (P * c_P) ** 2) ** (1.0 / 3.0)
    fac = np.sqrt(GM / a) / (1.0 - e * np.cos(E))
    vx_orb = -fac * np.sin(E)
    vy_orb = fac * np.sqrt(1.0 - e * e) * np.cos(E)

    cw, sw = np.cos(omega), np.sin(omega)
    vs1 = cw * vx_orb - sw * vy_orb
    vs2 = cos_i * (sw * vx_orb + cw * vy_orb)
    v2d_sorted = np.sort(np.hypot(vs1, vs2))

    P_F = np.empty(len(M_grid))
    for k, M in enumerate(M_grid):
        thresh = v_cut * (M_ref / M) ** (1.0 / 3.0)
        idx = np.searchsorted(v2d_sorted, thresh, side="right")
        P_F[k] = (n_mc - idx) / n_mc
    return P_F


@njit(cache=True)
def _composite_star_marginal_like(
    dx_as, dy_as, mu_x, dmu_x, mu_y, dmu_y, acc_x, dacc_x, acc_y, dacc_y,
    has_vlos, vlos_obs, dvlos_obs,
    M_star, M_dark, r_dark, M_bh, dark_profile,
    log_r_grid, M_unit_grid, Phi_unit_grid, phi_tid,
    d_kpc, x0_as, y0_as,
    r_max_orb, r_min_peri,
    gh_x, gh_w, gl_z_x, gl_z_w, gl_vz_x, gl_vz_w,
    include_acc, use_edd_df, E_edd, f_edd,
    bound_mode
):
    scale_as_pc = ARCSEC_RAD * d_kpc * 1e3
    rx = (dx_as - x0_as) * scale_as_pc
    ry = (dy_as - y0_as) * scale_as_pc
    R2 = rx * rx + ry * ry
    R = np.sqrt(R2)

    pm_to_v = K_MU_V * d_kpc
    acc_conv = _ACC_TO_MASYR2_PER_KPCINV / d_kpc
    inv_sqrt2pi = 1.0 / np.sqrt(2.0 * np.pi)
    jac_d = (scale_as_pc * pm_to_v) ** 2

    dlogr = log_r_grid[1] - log_r_grid[0]
    lr0 = log_r_grid[0]
    ng = len(log_r_grid)
    GM_bh = G_PC_KMS2 * M_bh

    total = 0.0
    n_gh, n_z, n_vz = len(gh_x), len(gl_z_x), len(gl_vz_x)

    for ix in range(n_gh):
        vx = (mu_x + dmu_x * gh_x[ix]) * pm_to_v
        wx = gh_w[ix]
        for iy in range(n_gh):
            vy = (mu_y + dmu_y * gh_x[iy]) * pm_to_v
            wxy = wx * gh_w[iy]
            v2d2 = vx * vx + vy * vy

            if bound_mode == 1:
                if GM_bh <= 0.0:
                    continue
                r_max_b = 2.0 * GM_bh / v2d2
                if r_max_b <= R:
                    continue
                z_max = min(np.sqrt(r_max_b * r_max_b - R2), r_max_orb)
            else:
                lr = np.log(max(R, 1e-6))
                if lr <= lr0:
                    ps = M_star * Phi_unit_grid[0]
                elif lr >= log_r_grid[ng - 1]:
                    ps = M_star * Phi_unit_grid[ng - 1]
                else:
                    ff = (lr - lr0) / dlogr
                    kk = int(ff)
                    fr = ff - kk
                    ps = M_star * (Phi_unit_grid[kk] * (1.0 - fr) + Phi_unit_grid[kk + 1] * fr)
                if M_dark > 0.0:
                    if dark_profile == 0:
                        pd = -G_PC_KMS2 * M_dark / np.sqrt(R * R + r_dark * r_dark)
                    elif dark_profile == 1:
                        pd = -G_PC_KMS2 * M_dark / (R + r_dark)
                    elif dark_profile == 2:
                        x = R / r_dark
                        pd = -G_PC_KMS2 * M_dark / R * math.erf(x * 0.7071067811865475) if x > 1e-6 else -G_PC_KMS2 * M_dark / r_dark * 0.7978845608028654
                    else:
                        pd = -(G_PC_KMS2 * M_dark / (1.5 * r_dark)) * (1.0 - (R / (R + r_dark)) ** 1.5)
                else:
                    pd = 0.0
                psi_R = phi_tid - (ps + pd - GM_bh / max(R, 1e-6))
                if 2.0 * psi_R <= v2d2:
                    continue

                z_lo_bs = 0.0
                z_hi_bs = r_max_orb
                r_hi = np.sqrt(R2 + z_hi_bs * z_hi_bs)
                lr = np.log(r_hi)
                if lr >= log_r_grid[ng - 1]:
                    ps = M_star * Phi_unit_grid[ng - 1]
                else:
                    ff = (lr - lr0) / dlogr
                    kk = int(ff)
                    fr = ff - kk
                    ps = M_star * (Phi_unit_grid[kk] * (1.0 - fr) + Phi_unit_grid[kk + 1] * fr)
                if M_dark > 0.0:
                    if dark_profile == 0:
                        pd = -G_PC_KMS2 * M_dark / np.sqrt(r_hi * r_hi + r_dark * r_dark)
                    elif dark_profile == 1:
                        pd = -G_PC_KMS2 * M_dark / (r_hi + r_dark)
                    elif dark_profile == 2:
                        pd = -G_PC_KMS2 * M_dark / r_hi * math.erf((r_hi / r_dark) * 0.7071067811865475)
                    else:
                        pd = -(G_PC_KMS2 * M_dark / (1.5 * r_dark)) * (1.0 - (r_hi / (r_hi + r_dark)) ** 1.5)
                else:
                    pd = 0.0
                psi_hi = phi_tid - (ps + pd - GM_bh / r_hi)
                if 2.0 * psi_hi >= v2d2:
                    z_max = r_max_orb
                else:
                    for _ in range(34):
                        zm = 0.5 * (z_lo_bs + z_hi_bs)
                        rm = np.sqrt(R2 + zm * zm)
                        lr = np.log(rm)
                        if lr <= lr0:
                            ps = M_star * Phi_unit_grid[0]
                        elif lr >= log_r_grid[ng - 1]:
                            ps = M_star * Phi_unit_grid[ng - 1]
                        else:
                            ff = (lr - lr0) / dlogr
                            kk = int(ff)
                            fr = ff - kk
                            ps = M_star * (Phi_unit_grid[kk] * (1.0 - fr) + Phi_unit_grid[kk + 1] * fr)
                        if M_dark > 0.0:
                            if dark_profile == 0:
                                pd = -G_PC_KMS2 * M_dark / np.sqrt(rm * rm + r_dark * r_dark)
                            elif dark_profile == 1:
                                pd = -G_PC_KMS2 * M_dark / (rm + r_dark)
                            elif dark_profile == 2:
                                pd = -G_PC_KMS2 * M_dark / rm * math.erf((rm / r_dark) * 0.7071067811865475)
                            else:
                                pd = -(G_PC_KMS2 * M_dark / (1.5 * r_dark)) * (1.0 - (rm / (rm + r_dark)) ** 1.5)
                        else:
                            pd = 0.0
                        psi_m = phi_tid - (ps + pd - GM_bh / rm)
                        if 2.0 * psi_m > v2d2:
                            z_lo_bs = zm
                        else:
                            z_hi_bs = zm
                    z_max = z_lo_bs

            if z_max <= 1e-9:
                continue

            z_half = 0.5 * z_max
            z_mid = 0.5 * z_max
            int_z = 0.0

            for iz in range(n_z):
                z = z_mid + z_half * gl_z_x[iz]
                r2 = R2 + z * z
                r = np.sqrt(r2)
                r3 = r2 * r

                lr = np.log(r)
                if lr <= lr0:
                    m_s = 0.0
                    ps = M_star * Phi_unit_grid[0]
                elif lr >= log_r_grid[ng - 1]:
                    m_s = M_star
                    ps = M_star * Phi_unit_grid[ng - 1]
                else:
                    ff = (lr - lr0) / dlogr
                    kk = int(ff)
                    fr = ff - kk
                    m_s = M_star * (M_unit_grid[kk] * (1.0 - fr) + M_unit_grid[kk + 1] * fr)
                    ps = M_star * (Phi_unit_grid[kk] * (1.0 - fr) + Phi_unit_grid[kk + 1] * fr)

                if M_dark > 0.0:
                    if dark_profile == 0:
                        u = r / r_dark
                        m_d = M_dark * (u ** 3) / ((1.0 + u * u) ** 1.5)
                        pd = -G_PC_KMS2 * M_dark / np.sqrt(r * r + r_dark * r_dark)
                    elif dark_profile == 1:
                        m_d = M_dark * (r / (r + r_dark)) ** 2
                        pd = -G_PC_KMS2 * M_dark / (r + r_dark)
                    elif dark_profile == 2:
                        x = r / r_dark
                        m_d = M_dark * (math.erf(x * 0.7071067811865475) - 0.7978845608028654 * x * math.exp(-0.5 * x * x))
                        pd = -G_PC_KMS2 * M_dark / r * math.erf(x * 0.7071067811865475) if x > 1e-6 else -G_PC_KMS2 * M_dark / r_dark * 0.7978845608028654
                    else:
                        m_d = M_dark * (r / (r + r_dark)) ** 2.5
                        pd = -(G_PC_KMS2 * M_dark / (1.5 * r_dark)) * (1.0 - (r / (r + r_dark)) ** 1.5)
                else:
                    m_d = 0.0
                    pd = 0.0

                m_enc = m_s + m_d + M_bh
                if include_acc:
                    ax_mod = (-G_PC_KMS2 * m_enc * rx / r3) * acc_conv
                    ay_mod = (-G_PC_KMS2 * m_enc * ry / r3) * acc_conv
                    chi2_a = ((acc_x - ax_mod) / dacc_x) ** 2 + ((acc_y - ay_mod) / dacc_y) ** 2
                    L_acc = np.exp(-0.5 * chi2_a)
                    if L_acc < 1e-300:
                        continue
                else:
                    L_acc = 1.0

                psi_r = (GM_bh / r) if bound_mode == 1 else (phi_tid - (ps + pd - GM_bh / r))
                vz2_max = 2.0 * psi_r - v2d2
                if vz2_max <= 0.0:
                    continue
                vz_lim = np.sqrt(vz2_max)
                if has_vlos:
                    lo_vz = max(-vz_lim, vlos_obs - 8.0 * dvlos_obs)
                    hi_vz = min(vz_lim, vlos_obs + 8.0 * dvlos_obs)
                    if hi_vz <= lo_vz:
                        continue
                else:
                    lo_vz, hi_vz = -vz_lim, vz_lim

                vz_mid = 0.5 * (lo_vz + hi_vz)
                vz_half = 0.5 * (hi_vz - lo_vz)
                int_vz = 0.0
                for iv in range(n_vz):
                    vz = vz_mid + vz_half * gl_vz_x[iv]
                    E_rel = psi_r - 0.5 * (v2d2 + vz * vz)
                    if E_rel <= 0.0:
                        continue
                    if use_edd_df == 1:
                        nE = len(E_edd)
                        if E_rel <= E_edd[0]:
                            fval = 0.0
                        elif E_rel >= E_edd[nE - 1]:
                            fval = f_edd[nE - 1]
                        else:
                            lo_e, hi_e = 0, nE - 1
                            while hi_e - lo_e > 1:
                                mid_e = (lo_e + hi_e) // 2
                                if E_edd[mid_e] <= E_rel:
                                    lo_e = mid_e
                                else:
                                    hi_e = mid_e
                            fr_e = (E_rel - E_edd[lo_e]) / max(E_edd[hi_e] - E_edd[lo_e], 1e-30)
                            fval = f_edd[lo_e] * (1.0 - fr_e) + f_edd[hi_e] * fr_e
                        if fval <= 0.0:
                            continue
                    else:
                        fval = 1.0

                    if has_vlos:
                        zv = (vz - vlos_obs) / dvlos_obs
                        w_v = inv_sqrt2pi / dvlos_obs * np.exp(-0.5 * zv * zv)
                    else:
                        w_v = 1.0
                    int_vz += gl_vz_w[iv] * fval * w_v

                int_z += gl_z_w[iz] * L_acc * (vz_half * int_vz)

            total += wxy * (2.0 * z_half * int_z)

    return total * jac_d


def exact_escape_mass_floor(stars, jeans_model, M_star, M_dark, r_dark,
                            d_kpc=5.429, r_tid=80.0, dark_profile=0,
                            x0_grid_as=None, y0_grid_as=None):
    if x0_grid_as is None:
        x0_grid_as = np.linspace(-2.5, 2.5, 101)
    if y0_grid_as is None:
        y0_grid_as = np.linspace(-2.5, 2.5, 101)

    scale_as_pc = ARCSEC_RAD * d_kpc * 1e3
    pm_to_v = K_MU_V * d_kpc

    v2_min, pos_x, pos_y = [], [], []
    for s in stars:
        vx = s["mu_ra"] * pm_to_v
        vy = s["mu_dec"] * pm_to_v
        vz = s["v_los"] if s["v_los"] is not None else 0.0
        v2_min.append(vx * vx + vy * vy + vz * vz)
        pos_x.append(s["dra_as"])
        pos_y.append(s["ddec_as"])
    v2_min = np.array(v2_min)
    pos_x = np.array(pos_x)
    pos_y = np.array(pos_y)

    X0, Y0 = np.meshgrid(x0_grid_as, y0_grid_as, indexing="ij")
    M_req = np.zeros_like(X0)
    for k in range(len(stars)):
        R_pc = np.maximum(np.hypot(pos_x[k] - X0, pos_y[k] - Y0) * scale_as_pc, 1e-5)
        vesc_cl = jeans_model.escape_velocity_kms(
            R_pc.ravel(), M_star, M_dark, r_dark, 0.0,
            r_tid=r_tid, dark_profile=dark_profile
        ).reshape(X0.shape)
        excess_v2 = np.maximum(0.0, v2_min[k] - vesc_cl ** 2)
        denom = 2.0 * G_PC_KMS2 * (1.0 / R_pc - (1.0 / r_tid if np.isfinite(r_tid) else 0.0))
        M_req = np.maximum(M_req, excess_v2 / denom)

    idx_min = np.unravel_index(np.argmin(M_req), M_req.shape)
    return float(M_req[idx_min]), float(X0[idx_min]), float(Y0[idx_min]), M_req


def mc_escape_mass_floor(stars, jeans_model, M_star, M_dark, r_dark,
                         d_kpc=5.429, r_tid=80.0, dark_profile=0,
                         x0_grid_as=None, y0_grid_as=None, n_mc=1000, seed=2026):
    """
    Propagate proper-motion and LOS velocity uncertainties into the deterministic
    escape-velocity mass floor via Monte Carlo re-optimization over IMBH position.
    """
    if x0_grid_as is None:
        x0_grid_as = np.linspace(-1.8, 1.8, 73)
    if y0_grid_as is None:
        y0_grid_as = np.linspace(-1.2, 1.8, 61)

    scale_as_pc = ARCSEC_RAD * d_kpc * 1e3
    pm_to_v = K_MU_V * d_kpc
    X0, Y0 = np.meshgrid(x0_grid_as, y0_grid_as, indexing="ij")
    n_st = len(stars)

    vesc_cl2 = np.empty((n_st,) + X0.shape)
    denom = np.empty((n_st,) + X0.shape)
    for k, s in enumerate(stars):
        R_pc = np.maximum(np.hypot(s["dra_as"] - X0, s["ddec_as"] - Y0) * scale_as_pc, 1e-5)
        vesc_cl = jeans_model.escape_velocity_kms(
            R_pc.ravel(), M_star, M_dark, r_dark, 0.0,
            r_tid=r_tid, dark_profile=dark_profile
        ).reshape(X0.shape)
        vesc_cl2[k] = vesc_cl * vesc_cl
        denom[k] = 2.0 * G_PC_KMS2 * (1.0 / R_pc - (1.0 / r_tid if np.isfinite(r_tid) else 0.0))

    rng = np.random.default_rng(seed)
    draws = np.empty(n_mc)
    for m in range(n_mc):
        M_req = np.zeros_like(X0)
        for k, s in enumerate(stars):
            vx = (s["mu_ra"] + rng.normal(0.0, s["dmu_ra"])) * pm_to_v
            vy = (s["mu_dec"] + rng.normal(0.0, s["dmu_dec"])) * pm_to_v
            vz = (s["v_los"] + rng.normal(0.0, s["dv_los"])) if s["v_los"] is not None else 0.0
            v2 = vx * vx + vy * vy + vz * vz
            M_req = np.maximum(M_req, np.maximum(0.0, v2 - vesc_cl2[k]) / denom[k])
        draws[m] = float(np.min(M_req))

    qs = np.percentile(draws, [1, 5, 16, 50, 84, 95, 99])
    return {
        "n_mc": int(n_mc),
        "q01": float(qs[0]), "q05": float(qs[1]), "q16": float(qs[2]),
        "q50": float(qs[3]), "q84": float(qs[4]), "q95": float(qs[5]), "q99": float(qs[6]),
    }


def pack_stars_arrays(stars):
    """Pack fast-star list of dicts into contiguous NumPy arrays for Numba grid evaluation."""
    return (
        np.array([s["dra_as"] for s in stars], dtype=np.float64),
        np.array([s["ddec_as"] for s in stars], dtype=np.float64),
        np.array([s["mu_ra"] for s in stars], dtype=np.float64),
        np.array([s["dmu_ra"] for s in stars], dtype=np.float64),
        np.array([s["mu_dec"] for s in stars], dtype=np.float64),
        np.array([s["dmu_dec"] for s in stars], dtype=np.float64),
        np.array([s["acc_ra"] for s in stars], dtype=np.float64),
        np.array([s["dacc_ra"] for s in stars], dtype=np.float64),
        np.array([s["acc_dec"] for s in stars], dtype=np.float64),
        np.array([s["dacc_dec"] for s in stars], dtype=np.float64),
        np.array([s["v_los"] is not None for s in stars], dtype=np.bool_),
        np.array([s["v_los"] if s["v_los"] is not None else 0.0 for s in stars], dtype=np.float64),
        np.array([s["dv_los"] if s["dv_los"] is not None else 1.0 for s in stars], dtype=np.float64),
    )


@njit(cache=True)
def _eval_stars_xy_grid_num(
    dra, ddec, mura, dmura, mudec, dmudec, accra, daccra, accdec, daccdec,
    has_vlos, vlos, dvlos,
    M_star, M_dark, r_dark, Mbh, dark_profile,
    log_r, M_unit, Phi_unit, phi_tid,
    d_kpc, x0_grid, y0_grid, r_max_orb, r_min_peri,
    gh_x, gh_w, gl_zx, gl_zw, gl_vzx, gl_vzw,
    include_acc, use_edd, E_edd, f_edd, bound_mode
):
    """Evaluate unnormalized joint log-likelihood sum_k ln L_k(x0, y0) over (x0, y0) grid."""
    nx = len(x0_grid)
    ny = len(y0_grid)
    ns = len(dra)
    out = np.full((nx, ny), -np.inf)
    for ix in range(nx):
        x0 = x0_grid[ix]
        for iy in range(ny):
            y0 = y0_grid[iy]
            lp = 0.0
            ok = True
            for k in range(ns):
                val = _composite_star_marginal_like(
                    dra[k], ddec[k], mura[k], dmura[k], mudec[k], dmudec[k],
                    accra[k], daccra[k], accdec[k], daccdec[k],
                    has_vlos[k], vlos[k], dvlos[k],
                    M_star, M_dark, r_dark, Mbh, dark_profile,
                    log_r, M_unit, Phi_unit, phi_tid,
                    d_kpc, x0, y0, r_max_orb, r_min_peri,
                    gh_x, gh_w, gl_zx, gl_zw, gl_vzx, gl_vzw,
                    include_acc, use_edd, E_edd, f_edd, bound_mode
                )
                if val <= 0.0:
                    ok = False
                    break
                lp += math.log(val)
            if ok:
                out[ix, iy] = lp
    return out
