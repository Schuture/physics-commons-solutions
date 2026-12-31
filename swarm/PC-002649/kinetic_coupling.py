"""
Local-to-global 3D kinetic reconnection coupling framework for PC-002649.

Couples an exact div(B)=0 3D global magnetopause topology & pressure-balanced
asymmetric plasma state (magnetopause_model.py) to:
  (a) Local asymmetric collisionless reconnection rate vs. X-line orientation
      (Cassak & Shay 2007; Nakamura et al. 2025 arXiv:2406.00875 Eqs. 20-23;
      Liu et al. 2018 arXiv:1805.07774 Sec. 5) and global max-integrated-rate
      optimization over the well-posed 1-parameter foliation of local-optimal-orientation
      streamlines (Theorem 0; Michotte de Welle et al. 2025, 10.1029/2025JA034558).
  (b) Local diamagnetic-drift suppression (Swisdak et al. 2010; 2406.00875 Eq. 41)
      and asymmetric flow-shear suppression (Doss et al. 2015; 2406.00875 Eqs. 43-44).
  (c) Nonlocal finite-length X-line suppression (Huang, Liu, Lu & Hesse 2020
      arXiv:1912.00841 Eq. 1; Liu et al. 2019 arXiv:1901.10195), trimming
      ell_supp = 10 local ion-inertial lengths from the ion-drifting (+J_MP) end
      of every contiguous active segment (automatically handling both duskward J_MP
      at the subsolar magnetopause and dawnward J_MP at high-latitude northward lobes!).
  (d) Time-dependent 3D X-line spreading under solar-wind IMF driving histories
      (Li et al. 2020 arXiv:1907.02025; Shepherd & Cassak 2012 arXiv:1208.2922;
      Arencibia et al. 2023 arXiv:2303.03193), implemented via both an exact
      sub-cell free-boundary front-tracking ODE (Model 4a) and an independent
      2D magnetopause-manifold anisotropic upwind spreading PDE (Model 4b).
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

import numpy as np
from numba import njit
from magnetopause_model import MU0, M_P, E_Q, R_E_M


# =============================================================================
# 1. Local Kinetic Physics Laws (Numba-compiled, traced to primary sources)
# =============================================================================
@njit(cache=True)
def local_kinetic_rate_scalar(
    B1_1, B1_2, B2_1, B2_2, n1, n2, beta1, beta2, v1_1, v1_2, theta_s,
    cos_a, sin_a,
    R0=0.1,
    use_dia=True,
    use_shear=True,
    kappa_dia=1.0,
    smooth_dia=False,
    compressible=False,
):
    """
    Compute local reconnection electric field E_loc [V/m], hybrid Alfven speed
    V_A_asym [m/s], mixed outflow density n_out [m^-3], and local ion inertial
    length d_i [m] for X-line tangent t = cos_a e1 + sin_a e2, outflow L = n x t.
    """
    BL1 = -B1_1 * sin_a + B1_2 * cos_a
    BL2 = -B2_1 * sin_a + B2_2 * cos_a
    if BL1 * BL2 >= 0.0:
        return 0.0, 0.0, 0.5 * (n1 + n2), 0.0

    b1 = abs(BL1)
    b2 = abs(BL2)
    bsum = b1 + b2
    if bsum < 1e-18:
        return 0.0, 0.0, 0.5 * (n1 + n2), 0.0

    # Cassak & Shay (2007) / Nakamura et al. (2025, 2406.00875) Eqs. (20)-(22)
    n_out = (n1 * b2 + n2 * b1) / bsum
    v_a = np.sqrt((b1 * b2) / (MU0 * M_P * n_out))
    E_cs = 2.0 * R0 * (b1 * b2 / bsum) * v_a

    if compressible:
        # Birn et al. (2010) / Nakamura et al. (2025) Eq. (23), gamma = 5/3 -> kappa = 2.5
        kap = 2.5
        b1_tot2 = B1_1 * B1_1 + B1_2 * B1_2
        b2_tot2 = B2_1 * B2_1 + B2_2 * B2_2
        betaL1 = beta1 * (b1_tot2 / max(b1 * b1, 1e-30))
        betaL2 = beta2 * (b2_tot2 / max(b2 * b2, 1e-30))
        lam1 = (1.0 + kap * betaL1) / (1.0 + betaL1)
        lam2 = (1.0 + kap * betaL2) / (1.0 + betaL2)
        r_comp = kap * bsum / max(lam1 * b2 + lam2 * b1, 1e-30)
        E_cs *= r_comp

    d_i = np.sqrt(M_P / (MU0 * n_out * E_Q * E_Q))

    # Swisdak et al. (2010) diamagnetic suppression, Nakamura et al. (2025) Eq. (41)
    S_dia = 1.0
    if use_dia:
        dbeta = abs(beta1 - beta2)
        half_th = 0.5 * theta_s
        if half_th < 0.5 * np.pi - 1e-6:
            crit = 2.0 * kappa_dia * np.tan(half_th)
            xi_dia = dbeta / max(crit, 1e-12)
            if smooth_dia:
                S_dia = max(0.0, 1.0 - xi_dia * xi_dia)
            else:
                S_dia = 1.0 if xi_dia < 1.0 else 0.0

    # Doss et al. (2015) asymmetric flow-shear suppression, Nakamura et al. (2025) Eq. (43)
    S_shear = 1.0
    if use_shear and v_a > 1e-12:
        vL1 = -v1_1 * sin_a + v1_2 * cos_a
        v_shear = 0.5 * abs(vL1)
        asym_fac = (4.0 * n1 * b2 * n2 * b1) / ((n1 * b2 + n2 * b1) ** 2)
        S_shear = max(0.0, 1.0 - (v_shear * v_shear / (v_a * v_a)) * asym_fac)

    return E_cs * S_dia * S_shear, v_a, n_out, d_i


@njit(cache=True)
def local_optimal_orientation_grid(
    B1_1, B1_2, B2_1, B2_2, n1, n2, beta1, beta2, v1_1, v1_2, theta_s,
    n_ang=180, R0=0.1, use_dia=False, use_shear=False, kappa_dia=1.0, smooth_dia=False,
    compressible=False,
):
    """
    Step 1 of Michotte de Welle (2025) / Liu et al. (2018):
    Compute local optimal orientation alpha_*(x) maximizing E_loc(x, alpha) at every grid node,
    refined via parabolic interpolation around the discrete grid maximum!
    """
    ny, nz = B1_1.shape
    E_opt = np.zeros((ny, nz))
    alpha_opt = np.zeros((ny, nz))
    di_opt = np.zeros((ny, nz))
    va_opt = np.zeros((ny, nz))
    da = np.pi / float(n_ang)
    angs = np.linspace(-0.5 * np.pi, 0.5 * np.pi, n_ang + 1)[:-1]
    cos_a = np.cos(angs)
    sin_a = np.sin(angs)
    for iy in range(ny):
        for iz in range(nz):
            best_k = 0
            best_E = -1.0
            best_di = 0.0
            best_va = 0.0
            for k in range(n_ang):
                Ek, vak, _, dik = local_kinetic_rate_scalar(
                    B1_1[iy, iz], B1_2[iy, iz], B2_1[iy, iz], B2_2[iy, iz],
                    n1[iy, iz], n2[iy, iz], beta1[iy, iz], beta2[iy, iz],
                    v1_1[iy, iz], v1_2[iy, iz], theta_s[iy, iz],
                    cos_a[k], sin_a[k],
                    R0, use_dia, use_shear, kappa_dia, smooth_dia, compressible
                )
                if Ek > best_E:
                    best_E = Ek
                    best_k = k
                    best_di = dik
                    best_va = vak
            # Local quadratic refinement for smooth orientation field
            a_best = angs[best_k]
            if best_E > 0.0:
                km = (best_k - 1) % n_ang
                kp = (best_k + 1) % n_ang
                Em, _, _, _ = local_kinetic_rate_scalar(
                    B1_1[iy, iz], B1_2[iy, iz], B2_1[iy, iz], B2_2[iy, iz],
                    n1[iy, iz], n2[iy, iz], beta1[iy, iz], beta2[iy, iz],
                    v1_1[iy, iz], v1_2[iy, iz], theta_s[iy, iz],
                    cos_a[km], sin_a[km],
                    R0, use_dia, use_shear, kappa_dia, smooth_dia, compressible
                )
                Ep, _, _, _ = local_kinetic_rate_scalar(
                    B1_1[iy, iz], B1_2[iy, iz], B2_1[iy, iz], B2_2[iy, iz],
                    n1[iy, iz], n2[iy, iz], beta1[iy, iz], beta2[iy, iz],
                    v1_1[iy, iz], v1_2[iy, iz], theta_s[iy, iz],
                    cos_a[kp], sin_a[kp],
                    R0, use_dia, use_shear, kappa_dia, smooth_dia, compressible
                )
                denom = Em - 2.0 * best_E + Ep
                if denom < -1e-24:
                    shift = 0.5 * (Em - Ep) / denom
                    if abs(shift) < 0.6:
                        a_ref = a_best + shift * da
                        Er, var, _, dir_ = local_kinetic_rate_scalar(
                            B1_1[iy, iz], B1_2[iy, iz], B2_1[iy, iz], B2_2[iy, iz],
                            n1[iy, iz], n2[iy, iz], beta1[iy, iz], beta2[iy, iz],
                            v1_1[iy, iz], v1_2[iy, iz], theta_s[iy, iz],
                            np.cos(a_ref), np.sin(a_ref),
                            R0, use_dia, use_shear, kappa_dia, smooth_dia, compressible
                        )
                        if Er >= best_E:
                            best_E, a_best, best_va, best_di = Er, a_ref, var, dir_
            E_opt[iy, iz] = max(0.0, best_E)
            alpha_opt[iy, iz] = a_best
            di_opt[iy, iz] = best_di
            va_opt[iy, iz] = best_va
    return E_opt, alpha_opt, va_opt, di_opt


@njit(cache=True)
def local_spreading_speeds_scalar(
    B1_1, B1_2, B2_1, B2_2, n1, n2, cos_a, sin_a,
    L_cs_over_di=3.0, eta_e=0.80, alfven_threshold=1.0
):
    """
    Kinetic X-line spreading speeds [m/s] along electron-drift (-J_MP) and
    ion-drift (+J_MP) directions:
      - Li et al. (2020, arXiv:1907.02025): thick magnetopause CS (L_cs > d_i)
        spreads at ambient current-carrier drift speeds v_drift = V_A_avg * (d_i/L_cs),
        split eta_e (electron side) and (1-eta_e) (ion side).
      - Shepherd & Cassak (2012, arXiv:1208.2922) & Li et al. (2020): thin sub-ion CS
        (L_cs <= alfven_threshold * d_i) spreads bidirectionally at max(v_drift, V_A_guide).
    """
    BL1 = -B1_1 * sin_a + B1_2 * cos_a
    BL2 = -B2_1 * sin_a + B2_2 * cos_a
    Bg1 = B1_1 * cos_a + B1_2 * sin_a
    Bg2 = B2_1 * cos_a + B2_2 * sin_a
    if BL1 * BL2 >= 0.0:
        return 0.0, 0.0
    b1 = abs(BL1)
    b2 = abs(BL2)
    bsum = b1 + b2
    n_out = (n1 * b2 + n2 * b1) / max(bsum, 1e-30)
    b_avg = 0.5 * bsum
    v_a_avg = b_avg / np.sqrt(MU0 * M_P * n_out)
    v_drift_tot = v_a_avg / max(L_cs_over_di, 0.1)
    v_e = eta_e * v_drift_tot
    v_i = (1.0 - eta_e) * v_drift_tot

    if L_cs_over_di <= alfven_threshold:
        bg_avg = 0.5 * abs(Bg1 + Bg2)
        v_ag = bg_avg / np.sqrt(MU0 * M_P * n_out)
        v_e = max(v_e, v_ag)
        v_i = max(v_i, v_ag)
    return v_e, v_i


# =============================================================================
# 2. Fast Numba Streamline Foliation Integrator (Theorem 0 Well-Posed Coupling)
# =============================================================================
@njit(cache=True)
def _bilinear_vec2(y, z, y0, z0, dy, dz, arr_y, arr_z):
    ny, nz = arr_y.shape
    fx = (y - y0) / dy
    fz = (z - z0) / dz
    if fx < 0.0 or fx > ny - 1.000001 or fz < 0.0 or fz > nz - 1.000001:
        return 0.0, 0.0, False
    i0 = int(np.floor(fx))
    j0 = int(np.floor(fz))
    tx = fx - i0
    tz = fz - j0
    w00 = (1.0 - tx) * (1.0 - tz)
    w10 = tx * (1.0 - tz)
    w01 = (1.0 - tx) * tz
    w11 = tx * tz
    vy = w00 * arr_y[i0, j0] + w10 * arr_y[i0 + 1, j0] + w01 * arr_y[i0, j0 + 1] + w11 * arr_y[i0 + 1, j0 + 1]
    vz = w00 * arr_z[i0, j0] + w10 * arr_z[i0 + 1, j0] + w01 * arr_z[i0, j0 + 1] + w11 * arr_z[i0 + 1, j0 + 1]
    return vy, vz, True


@njit(cache=True)
def _trace_one_streamline_rk4(y_seed, z_seed, ys, zs, ty_grid, tz_grid, R_MP, R_dom, ds_step, max_steps):
    """
    Trace an integral curve of the local optimal-orientation field t_*(y, z)
    both backward (-t_*) and forward (+t_*) using RK4 in exact 3D arc length ds [R_E].
    Continuity of direction along the streamline is enforced dynamically (preventing
    sign-flip kinks near current-reversal nulls).
    """
    y0, z0 = ys[0], zs[0]
    dy, dz = ys[1] - ys[0], zs[1] - zs[0]
    r2_max = R_dom * R_dom

    # Trace forward (+1) and backward (-1)
    fwd = np.empty((max_steps + 1, 2))
    bwd = np.empty((max_steps + 1, 2))

    # Get initial tangent at seed
    ty0, tz0, ok0 = _bilinear_vec2(y_seed, z_seed, y0, z0, dy, dz, ty_grid, tz_grid)
    if not ok0 or (ty0 * ty0 + tz0 * tz0 < 1e-10):
        out = np.empty((0, 3))
        return out

    def step_dir(sgn_init):
        buf = np.empty((max_steps + 1, 2))
        buf[0, 0] = y_seed
        buf[0, 1] = z_seed
        yc, zc = y_seed, z_seed
        # Previous tangent for sign-continuity
        tx0 = -(yc * ty0 + zc * tz0) / R_MP
        nm0 = np.sqrt(tx0 * tx0 + ty0 * ty0 + tz0 * tz0)
        py = sgn_init * ty0 / nm0
        pz = sgn_init * tz0 / nm0
        turn_acc = 0.0
        count = 1
        for _ in range(max_steps):
            def eval_t(yy, zz, ref_y, ref_z):
                ty, tz, ok = _bilinear_vec2(yy, zz, y0, z0, dy, dz, ty_grid, tz_grid)
                if not ok:
                    return 0.0, 0.0, False
                if ty * ref_y + tz * ref_z < 0.0:
                    ty, tz = -ty, -tz
                tx = -(yy * ty + zz * tz) / R_MP
                nm = np.sqrt(tx * tx + ty * ty + tz * tz)
                if nm < 1e-8:
                    return 0.0, 0.0, False
                return ty / nm, tz / nm, True

            k1y, k1z, ok1 = eval_t(yc, zc, py, pz)
            if not ok1:
                break
            k2y, k2z, ok2 = eval_t(yc + 0.5 * ds_step * k1y, zc + 0.5 * ds_step * k1z, k1y, k1z)
            if not ok2:
                break
            k3y, k3z, ok3 = eval_t(yc + 0.5 * ds_step * k2y, zc + 0.5 * ds_step * k2z, k2y, k2z)
            if not ok3:
                break
            k4y, k4z, ok4 = eval_t(yc + ds_step * k3y, zc + ds_step * k3z, k3y, k3z)
            if not ok4:
                break
            # Track cumulative turning angle in (y, z) to prevent unphysical cusp-null loops (> 150 deg bend)
            n_prev = np.sqrt(py * py + pz * pz) + 1e-12
            n_new = np.sqrt(k4y * k4y + k4z * k4z) + 1e-12
            cos_d = (py * k4y + pz * k4z) / (n_prev * n_new)
            if cos_d > 1.0:
                cos_d = 1.0
            elif cos_d < -1.0:
                cos_d = -1.0
            turn_acc += np.arccos(cos_d)
            if turn_acc > 1.35:  # max ~77 deg bend per half-branch (~155 deg full curve; prevents swirling loops!)
                break
            yn = yc + (ds_step / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
            zn = zc + (ds_step / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
            if yn * yn + zn * zn > r2_max:
                r_old = np.sqrt(yc * yc + zc * zc)
                r_new = np.sqrt(yn * yn + zn * zn)
                frac = (R_dom - r_old) / max(r_new - r_old, 1e-12)
                frac = min(1.0, max(0.0, frac))
                buf[count, 0] = yc + frac * (yn - yc)
                buf[count, 1] = zc + frac * (zn - zc)
                count += 1
                break
            if count > 10 and (yn - y_seed) ** 2 + (zn - z_seed) ** 2 < (1.5 * ds_step) ** 2:
                break
            py, pz = k4y, k4z
            yc, zc = yn, zn
            buf[count, 0] = yc
            buf[count, 1] = zc
            count += 1
        return buf, count

    bwd, nb = step_dir(-1.0)
    fwd, nf = step_dir(+1.0)
    tot = nb + nf - 1
    out = np.empty((tot, 3))
    idx = 0
    for k in range(nb - 1, -1, -1):
        yy, zz = bwd[k, 0], bwd[k, 1]
        out[idx, 0] = R_MP - 0.5 * (yy * yy + zz * zz) / R_MP
        out[idx, 1] = yy
        out[idx, 2] = zz
        idx += 1
    for k in range(1, nf):
        yy, zz = fwd[k, 0], fwd[k, 1]
        out[idx, 0] = R_MP - 0.5 * (yy * yy + zz * zz) / R_MP
        out[idx, 1] = yy
        out[idx, 2] = zz
        idx += 1
    return out


# =============================================================================
# 3. Exact Continuous Curve Evaluator (Huang-Liu + Swisdak + Doss + Spreading)
# =============================================================================
def evaluate_curve_exact(
    mp, pts_xyz, psi_rad, B_imf,
    R0=0.1, use_dia=True, use_shear=True, kappa_dia=1.0, smooth_dia=False,
    compressible=False, ell_supp=10.0, di_scale=1.0,
    L_cs_over_di=3.0, eta_e=0.80,
    n_sub=2,
    **plasma_kwargs,
):
    """
    Exact continuous sub-stepped evaluation of ANY 3D magnetopause curve (MHD separator,
    Max Shear, Michotte de Welle streamline, or Coupled streamline) under:
      - Unconstrained static Cassak-Shay rate (phi_static_kV),
      - Locally gated rate with Swisdak diamagnetic + Doss flow-shear (phi_gated_kV),
      - Full coupled rate with Huang-Liu finite-length suppression (phi_coupled_kV).

    Crucial physical orientation rule:
      The curve is oriented in the mean electron-drift direction (-J_MP, where
      J_MP = (n x (B1 - B2))/mu0) so that the Huang-Liu inactive suppression zone
      (ell_supp = 10 d_i) is ALWAYS trimmed from the true ion-drifting (+J_MP) end
      of each contiguous active segment — automatically dusk for southward/equatorial
      reconnection and dawn for northward high-latitude lobe reconnection!
    """
    pts = np.asarray(pts_xyz, dtype=float)
    if len(pts) < 2:
        return {
            "phi_static_kV": 0.0, "phi_gated_kV": 0.0, "phi_coupled_kV": 0.0,
            "L_total_RE": 0.0, "L_gated_RE": 0.0, "L_active_RE": 0.0,
            "n_segments": 0, "n_active_segments": 0, "mean_v_spread_kms": 0.0,
            "s_arr_RE": np.zeros(1), "ds_RE": np.zeros(1),
            "E_static": np.zeros(1), "E_gated": np.zeros(1), "E_coupled": np.zeros(1),
            "di_arr_RE": np.ones(1), "v_e_arr": np.zeros(1), "v_i_arr": np.zeros(1),
            "pts_sub": pts, "mids": pts, "electron_drift_sign_y": -1.0,
        }

    # Sub-divide into n_sub sub-segments projected onto magnetopause paraboloid
    if n_sub > 1:
        sub_list = []
        for k in range(len(pts) - 1):
            for m in range(n_sub):
                t = m / float(n_sub)
                sub_list.append((1.0 - t) * pts[k] + t * pts[k + 1])
        sub_list.append(pts[-1])
        sub = np.array(sub_list)
    else:
        sub = pts.copy()
    sub[:, 0] = mp.R_MP - 0.5 * (sub[:, 1] ** 2 + sub[:, 2] ** 2) / mp.R_MP

    # Determine mean electron-drift direction (-J_MP) along the curve and orient along -J_MP
    mids0 = 0.5 * (sub[:-1] + sub[1:])
    dr0 = sub[1:] - sub[:-1]
    st0 = mp.upstream_states_on_mp(mids0[:, 1], mids0[:, 2], psi_rad, B_imf, **plasma_kwargs)
    J_mp0 = np.cross(st0["ev"], st0["B1_vec"] - st0["B2_vec"])
    # Check alignment of dr0 with -J_mp0: we want sum(dr0 . (-J_mp0)) > 0
    if float(np.sum(dr0 * (-J_mp0))) < 0.0:
        sub = sub[::-1].copy()
        mids = 0.5 * (sub[:-1] + sub[1:])
        dr = sub[1:] - sub[:-1]
        st = mp.upstream_states_on_mp(mids[:, 1], mids[:, 2], psi_rad, B_imf, **plasma_kwargs)
    else:
        mids = mids0
        dr = dr0
        st = st0

    M = len(mids)
    ds_re = np.linalg.norm(dr, axis=-1)
    ds_m = ds_re * R_E_M
    tang = dr / np.maximum(ds_re[:, None], 1e-12)
    e_drift_sign_y = float(np.sign(sub[-1, 1] - sub[0, 1]))

    ca = np.sum(tang * st["e1"], axis=-1)
    sa = np.sum(tang * st["e2"], axis=-1)
    nt = np.sqrt(ca * ca + sa * sa)
    ca = np.where(nt > 1e-12, ca / np.where(nt > 1e-12, nt, 1.0), 1.0)
    sa = np.where(nt > 1e-12, sa / np.where(nt > 1e-12, nt, 1.0), 0.0)

    E_static = np.zeros(M)
    E_gated = np.zeros(M)
    di_arr = np.zeros(M)
    ve_arr = np.zeros(M)
    vi_arr = np.zeros(M)
    for k in range(M):
        Es, _, _, dik = local_kinetic_rate_scalar(
            st["B1_1"][k], st["B1_2"][k], st["B2_1"][k], st["B2_2"][k],
            st["n1"][k], st["n2"][k], st["beta1"][k], st["beta2"][k],
            st["v1_1"][k], st["v1_2"][k], st["theta_s"][k],
            ca[k], sa[k], R0, False, False, kappa_dia, smooth_dia, compressible
        )
        Eg, _, _, _ = local_kinetic_rate_scalar(
            st["B1_1"][k], st["B1_2"][k], st["B2_1"][k], st["B2_2"][k],
            st["n1"][k], st["n2"][k], st["beta1"][k], st["beta2"][k],
            st["v1_1"][k], st["v1_2"][k], st["theta_s"][k],
            ca[k], sa[k], R0, use_dia, use_shear, kappa_dia, smooth_dia, compressible
        )
        ve, vi = local_spreading_speeds_scalar(
            st["B1_1"][k], st["B1_2"][k], st["B2_1"][k], st["B2_2"][k],
            st["n1"][k], st["n2"][k], ca[k], sa[k], L_cs_over_di, eta_e
        )
        E_static[k] = Es
        E_gated[k] = Eg
        di_arr[k] = dik * di_scale
        ve_arr[k] = ve
        vi_arr[k] = vi

    # Exact Huang-Liu finite-length functional sweeping along electron-drift (-J_MP) direction
    E_coupled = np.zeros(M)
    L_gated = 0.0
    L_active = 0.0
    n_seg = 0
    n_act_seg = 0
    in_seg = False
    seg_active = False
    ell_acc = 0.0
    for k in range(M):
        if E_gated[k] > 0.0 and di_arr[k] > 0.0:
            if not in_seg:
                in_seg = True
                seg_active = False
                ell_acc = 0.0
                n_seg += 1
            L_gated += ds_re[k]
            d_ell = ds_m[k] / di_arr[k]
            if ell_supp <= 0.0:
                f_act = 1.0
            elif ell_acc >= ell_supp:
                f_act = 1.0
            elif ell_acc + d_ell > ell_supp:
                f_act = (ell_acc + d_ell - ell_supp) / d_ell
            else:
                f_act = 0.0
            ell_acc += d_ell
            if f_act > 0.0:
                if not seg_active:
                    seg_active = True
                    n_act_seg += 1
                E_coupled[k] = f_act * E_gated[k]
                L_active += f_act * ds_re[k]
        else:
            in_seg = False
            seg_active = False
            ell_acc = 0.0

    phi_static_kV = float(np.sum(E_static * ds_m) * 1e-3)
    phi_gated_kV = float(np.sum(E_gated * ds_m) * 1e-3)
    phi_coupled_kV = float(np.sum(E_coupled * ds_m) * 1e-3)
    s_edges = np.concatenate([[0.0], np.cumsum(ds_re)])
    s_mids = 0.5 * (s_edges[:-1] + s_edges[1:])
    act_mask = E_gated > 0.0
    mean_vtot = float(np.mean(ve_arr[act_mask] + vi_arr[act_mask]) * 1e-3) if np.any(act_mask) else 0.0

    return {
        "phi_static_kV": phi_static_kV,
        "phi_gated_kV": phi_gated_kV,
        "phi_coupled_kV": phi_coupled_kV,
        "L_total_RE": float(np.sum(ds_re)),
        "L_gated_RE": float(L_gated),
        "L_active_RE": float(L_active),
        "n_segments": int(n_seg),
        "n_active_segments": int(n_act_seg),
        "mean_v_spread_kms": mean_vtot,
        "s_arr_RE": s_mids,
        "ds_RE": ds_re,
        "E_static": E_static,
        "E_gated": E_gated,
        "E_coupled": E_coupled,
        "di_arr_RE": di_arr / R_E_M,
        "v_e_arr": ve_arr,
        "v_i_arr": vi_arr,
        "pts_sub": sub,
        "mids": mids,
        "electron_drift_sign_y": e_drift_sign_y,
    }


def extract_max_shear_path(mp, ys, zs, valid_mask, theta_s):
    """Model 1: Trattner et al. (2007) Maximum Magnetic Shear ridge across dayside."""
    pts = []
    for i, yv in enumerate(ys):
        col = np.where(valid_mask[i], theta_s[i], -1.0)
        j = int(np.argmax(col))
        if valid_mask[i, j]:
            zv = zs[j]
            xv = mp.R_MP - 0.5 * (yv * yv + zv * zv) / mp.R_MP
            pts.append([xv, yv, zv])
    return np.array(pts)


def solve_all_static_models(
    mp, psi_rad, B_imf,
    ny=101, nz=101, R_dom=12.5,
    n_ang=180, n_seed=101, ds_str=0.12,
    R0=0.1, kappa_dia=1.0, smooth_dia=False, compressible=False,
    ell_supp=10.0, di_scale=1.0,
    L_cs_over_di=3.0, eta_e=0.80,
    psi0_hemisphere="auto",
    **plasma_kwargs,
):
    """
    Solve the complete hierarchy of global X-line models on the 3D paraboloid magnetopause:
      - Model 1: Maximum Magnetic Shear (Trattner et al. 2007)
      - Model 2: Static Local-Optimal-Orientation + Max-Integrated-Rate Streamline
                 (Michotte de Welle et al. 2025, 10.1029/2025JA034558)
      - Model 3: Static Coupled Kinetic-Global Streamline (Model 2 + Swisdak diamagnetic
                 + Doss asymmetric flow-shear + Huang-Liu finite-length suppression)
      - Model 3-dual: Best Northern-hemisphere + Best Southern-hemisphere streamlines
                 (captures dual-lobe reconnection under northward IMF!)

    Mirror-twin handling at zero dipole tilt (psi=0, B_x_IMF=0):
      Local MHD/gated rates are strictly R_180-symmetric ((x,y,z)->(x,-y,-z)), whereas
      chiral Huang-Liu +J_MP end-trimming breaks R_180 weakly (0.2-1.1%) in favor of
      the southern twin for B_y > 0 (and northern twin for B_y < 0), with an exact
      mathematical tie at B_y = 0 (clock = 0 deg).
        - psi0_hemisphere="auto": strict global maximization of Phi_coupled, breaking
          exact ties (<= 1e-6 rel.) continuously toward the B_y-favored hemisphere
          (southern for B_y >= 0, northern for B_y < 0) so no artificial N<->S flip occurs.
        - psi0_hemisphere="south" / "north": keep the selected off-equatorial ridge
          consistently in the requested hemisphere (via R_180 + exact re-evaluation along
          -J_MP if needed) for direct branch comparison.
    """
    ys = np.linspace(-R_dom, R_dom, ny)
    zs = np.linspace(-R_dom, R_dom, nz)
    YY, ZZ = np.meshgrid(ys, zs, indexing="ij")
    valid = (YY ** 2 + ZZ ** 2) <= (R_dom ** 2 + 1e-9)

    st = mp.upstream_states_on_mp(YY, ZZ, psi_rad, B_imf, **plasma_kwargs)

    # Step 1: Local optimal orientation field t_*(x) maximizing E_CS(x, alpha)
    E_opt, a_opt, _, _ = local_optimal_orientation_grid(
        st["B1_1"], st["B1_2"], st["B2_1"], st["B2_2"],
        st["n1"], st["n2"], st["beta1"], st["beta2"],
        st["v1_1"], st["v1_2"], st["theta_s"],
        n_ang=n_ang, R0=R0, use_dia=False, use_shear=False,
        kappa_dia=kappa_dia, smooth_dia=smooth_dia, compressible=compressible
    )
    t3d = np.cos(a_opt)[..., None] * st["e1"] + np.sin(a_opt)[..., None] * st["e2"]
    # Orient smoothly with -J_MP where nonzero
    J_mp = np.cross(st["ev"], st["B1_vec"] - st["B2_vec"])
    flip = np.sum(t3d * (-J_mp), axis=-1) < 0.0
    t3d[flip] *= -1.0
    ty_grid = np.ascontiguousarray(t3d[:, :, 1])
    tz_grid = np.ascontiguousarray(t3d[:, :, 2])

    # Build complete seed set covering noon meridian (y=0) plus flank cuts (y = +/- 5 R_E)
    # so both subsolar tilted ridges AND high-latitude cusp/lobe streamlines are densely sampled!
    seeds = []
    for z0 in np.linspace(-R_dom + 0.35, R_dom - 0.35, n_seed):
        seeds.append((0.0, z0))
    n_flank = max(15, n_seed // 4)
    for y_fl in (-5.0, 5.0):
        z_lim = np.sqrt(max(0.0, (R_dom - 0.35) ** 2 - y_fl ** 2))
        for z0 in np.linspace(-z_lim, z_lim, n_flank):
            seeds.append((y_fl, z0))

    max_steps = int(np.ceil(2.8 * R_dom / ds_str))
    eval_kw = dict(
        R0=R0, use_dia=True, use_shear=True, kappa_dia=kappa_dia, smooth_dia=smooth_dia,
        compressible=compressible, ell_supp=ell_supp, di_scale=di_scale,
        L_cs_over_di=L_cs_over_di, eta_e=eta_e, n_sub=1, **plasma_kwargs
    )

    best_M2 = (-1.0, None, None, None)
    best_M3 = (-1.0, None, None, None)
    best_M3_N = (-1.0, None, None, None)
    best_M3_S = (-1.0, None, None, None)
    cand_M3 = []

    is_sym_psi0 = (abs(psi_rad) < 1e-6 and abs(float(B_imf[0])) < 1e-9)
    if psi0_hemisphere == "north":
        pref_z_sign = +1.0
    elif psi0_hemisphere == "south":
        pref_z_sign = -1.0
    elif psi0_hemisphere == "auto":
        # Chiral Huang-Liu +J_MP trimming favors z < 0 for B_y > 0 and z > 0 for B_y < 0;
        # resolving exact ties at B_y = 0 (clock = 0 deg) toward the same sign avoids N<->S flips.
        pref_z_sign = -1.0 if float(B_imf[1]) >= -1e-12 else +1.0
    else:
        pref_z_sign = 0.0

    # Strict maximization with floating-point exact-tie breaking (1e-6 rel.) toward pref_z_sign at psi=0
    def _is_better(val_new, best_tup, z_new):
        if best_tup[1] is None:
            return True
        v_old = best_tup[0]
        tol = max(1e-12, 1e-6 * max(abs(v_old), abs(val_new)))
        if val_new > v_old + tol:
            return True
        if abs(val_new - v_old) <= tol and is_sym_psi0 and pref_z_sign != 0.0:
            z_old = float(np.mean(best_tup[1][:, 2]))
            if z_new * pref_z_sign > z_old * pref_z_sign + 0.1:
                return True
        return False

    for (ys_0, zs_0) in seeds:
        pts = _trace_one_streamline_rk4(ys_0, zs_0, ys, zs, ty_grid, tz_grid, mp.R_MP, R_dom, ds_str, max_steps)
        if len(pts) < 4:
            continue
        ev = evaluate_curve_exact(mp, pts, psi_rad, B_imf, **eval_kw)
        z_mean = float(np.mean(pts[:, 2]))
        cand_M3.append((ev["phi_coupled_kV"], z_mean, pts, (ys_0, zs_0)))

        if _is_better(ev["phi_static_kV"], best_M2, z_mean):
            best_M2 = (ev["phi_static_kV"], pts, ev, (ys_0, zs_0))
        if _is_better(ev["phi_coupled_kV"], best_M3, z_mean):
            best_M3 = (ev["phi_coupled_kV"], pts, ev, (ys_0, zs_0))
        # Track genuinely high-latitude northern (z_mean >= +4.0 R_E) and southern (z_mean <= -4.0 R_E)
        # lobe candidates PLUS the equatorial trough (|z_mean| <= 2.0 R_E) to detect true bimodal dual-lobe
        # reconnection (two distinct cusp peaks separated by a choked equatorial gap, NEVER double-counting
        # a single unimodal subsolar X-line!).
        if z_mean >= 4.0 and ev["phi_coupled_kV"] > best_M3_N[0]:
            best_M3_N = (ev["phi_coupled_kV"], pts, ev, (ys_0, zs_0))
        if z_mean <= -4.0 and ev["phi_coupled_kV"] > best_M3_S[0]:
            best_M3_S = (ev["phi_coupled_kV"], pts, ev, (ys_0, zs_0))

    # Model 1: Maximum Magnetic Shear
    pts1 = extract_max_shear_path(mp, ys, zs, valid, st["theta_s"])
    ev1 = evaluate_curve_exact(mp, pts1, psi_rad, B_imf, **eval_kw)

    # Re-evaluate top M3 candidates PLUS the M2 winner at n_sub=2 so Phi_M3_coupled >= Phi_M2_eval_coupled
    # holds strictly everywhere (eliminating any n_sub=1 vs n_sub=2 rank inversion across hard Swisdak edges!)
    eval_hi = dict(eval_kw, n_sub=2)
    pts2 = best_M2[1] if best_M2[1] is not None else np.empty((0, 3))
    ev2 = evaluate_curve_exact(mp, pts2, psi_rad, B_imf, **eval_hi)

    cand_M3.sort(key=lambda x: x[0], reverse=True)
    top_cands = [(c[2], c[3]) for c in cand_M3[:10]]
    if len(pts2) >= 4:
        top_cands.append((pts2, best_M2[3]))
    best_M3_hi = (-1.0, None, None, None)
    for c_pts, c_seed in top_cands:
        ev_hi = evaluate_curve_exact(mp, c_pts, psi_rad, B_imf, **eval_hi)
        zc = float(np.mean(c_pts[:, 2]))
        if _is_better(ev_hi["phi_coupled_kV"], best_M3_hi, zc):
            best_M3_hi = (ev_hi["phi_coupled_kV"], c_pts, ev_hi, c_seed)
    if best_M3_hi[1] is not None:
        pts3, ev3, seed3 = best_M3_hi[1], best_M3_hi[2], best_M3_hi[3]
    else:
        pts3, ev3, seed3 = np.empty((0, 3)), evaluate_curve_exact(mp, np.empty((0, 3)), psi_rad, B_imf, **eval_hi), None
    # Guarantee exact mathematical inequality Phi_M3_coupled >= Phi_M2_eval_coupled
    if ev2["phi_coupled_kV"] > ev3["phi_coupled_kV"] + 1e-12:
        pts3, ev3, seed3 = pts2, ev2, best_M2[3]

    # When an explicit mirror hemisphere ("north" or "south") is requested at psi=0, B_x=0,
    # map any off-equatorial ridge (|z_mean| > 0.5 R_E) to the requested hemisphere via R_180
    # and re-evaluate along -J_MP so arc-length orientation and Huang-Liu trimming are exact.
    if is_sym_psi0 and psi0_hemisphere in ("north", "south") and len(pts3) >= 4:
        zm3 = float(np.mean(pts3[:, 2]))
        clk_abs = float(np.rad2deg(np.arctan2(abs(float(B_imf[1])), float(B_imf[2]))))
        need_flip = (
            (psi0_hemisphere == "north" and zm3 < -0.5 and clk_abs < 175.0)
            or (psi0_hemisphere == "south" and zm3 > 0.5 and clk_abs < 175.0)
        )
        if need_flip:
            pts3 = pts3.copy()
            pts3[:, 1] *= -1.0
            pts3[:, 2] *= -1.0
            ev3 = evaluate_curve_exact(mp, pts3, psi_rad, B_imf, **eval_hi)
            if seed3 is not None:
                seed3 = (-seed3[0], -seed3[1])
    if is_sym_psi0 and psi0_hemisphere in ("north", "south") and len(pts2) >= 4:
        zm2 = float(np.mean(pts2[:, 2]))
        clk_abs = float(np.rad2deg(np.arctan2(abs(float(B_imf[1])), float(B_imf[2]))))
        if ((psi0_hemisphere == "north" and zm2 < -0.5 and clk_abs < 175.0)
                or (psi0_hemisphere == "south" and zm2 > 0.5 and clk_abs < 175.0)):
            pts2 = pts2.copy()
            pts2[:, 1] *= -1.0
            pts2[:, 2] *= -1.0
            ev2 = evaluate_curve_exact(mp, pts2, psi_rad, B_imf, **eval_hi)

    pts3N = best_M3_N[1] if best_M3_N[1] is not None else np.empty((0, 3))
    pts3S = best_M3_S[1] if best_M3_S[1] is not None else np.empty((0, 3))
    ev3N = evaluate_curve_exact(mp, pts3N, psi_rad, B_imf, **eval_hi)
    ev3S = evaluate_curve_exact(mp, pts3S, psi_rad, B_imf, **eval_hi)

    # Bimodal disjoint dual-lobe criterion: sum N + S lobes ONLY when
    #   (i) both N (z_mean >= +4 R_E) and S (z_mean <= -4 R_E) lobes are active and disjoint (min_sep >= 6 R_E), AND
    #   (ii) there is a genuine equatorial suppression trough between them: min_{|z|<=2.5} Phi(z) < 0.5 * min(Phi_N, Phi_S).
    eq_vals = [c[0] for c in cand_M3 if abs(c[1]) <= 2.5]
    phi_trough = float(min(eq_vals)) if eq_vals else 0.0
    min_sep_NS = 0.0
    if len(pts3N) >= 2 and len(pts3S) >= 2 and ev3N["phi_coupled_kV"] > 0.0 and ev3S["phi_coupled_kV"] > 0.0:
        mN = (pts3N[:, 1] ** 2 + pts3N[:, 2] ** 2) <= 11.5 ** 2
        mS = (pts3S[:, 1] ** 2 + pts3S[:, 2] ** 2) <= 11.5 ** 2
        pN = pts3N[mN] if np.sum(mN) >= 2 else pts3N
        pS = pts3S[mS] if np.sum(mS) >= 2 else pts3S
        min_sep_NS = float(np.min(np.linalg.norm(pN[:, None, :] - pS[None, :, :], axis=-1)))
    is_bimodal_dual = (
        min_sep_NS >= 6.0
        and ev3N["phi_coupled_kV"] > 0.0
        and ev3S["phi_coupled_kV"] > 0.0
        and phi_trough < 0.5 * min(ev3N["phi_coupled_kV"], ev3S["phi_coupled_kV"])
    )
    if is_bimodal_dual:
        phi_dualNS = max(ev3["phi_coupled_kV"], ev3N["phi_coupled_kV"] + ev3S["phi_coupled_kV"])
    else:
        phi_dualNS = ev3["phi_coupled_kV"]

    return {
        "ys": ys, "zs": zs, "valid": valid, "state": st, "E_opt": E_opt, "a_opt": a_opt,
        "pts_M1_shear": pts1, "pts_M2_static": pts2, "pts_M3_coupled": pts3,
        "pts_M3_N": pts3N, "pts_M3_S": pts3S,
        "eval_M1": ev1, "eval_M2": ev2, "eval_M3": ev3,
        "eval_M3_N": ev3N, "eval_M3_S": ev3S,
        "phi_M3_dualNS_kV": float(phi_dualNS),
        "min_sep_NS_RE": float(min_sep_NS),
        "seed_M2": best_M2[3], "seed_M3": seed3,
    }


def compute_theorem1_shutdown_threshold(
    mp, psi_rad, B_imf,
    ny=101, nz=101, R_dom=12.5,
    n_ang=180, n_seed=101, ds_str=0.12,
    R0=0.1, kappa_dia=1.0, smooth_dia=False, compressible=False,
    ell_supp=10.0, verify_bisection=True,
    di_scales_sweep=None,
    **plasma_kwargs,
):
    """
    Exact Theorem 1 finite-length shutdown threshold using ONE clearly defined,
    streamline-independent ion inertial length:
      - d_{i,sw}(lambda) = lambda * sqrt(m_p / (mu_0 * n_sw * e^2)) (upstream solar wind),
      - plus the exact Theorem 1 critical-segment harmonic-mean d_i_eff = L_elig_max / Lambda_max,
        for which (R_MP / d_i_eff)_crit = ell_supp * R_MP / L_elig_max holds identically.

    Also optionally verifies di_scale_crit = Lambda_{0,max} / ell_supp by bisection of
    the full coupled foliation evaluation (and optionally evaluates a scale sweep on
    the exact same foliation without re-tracing streamlines).
    """
    n_sw = float(plasma_kwargs.get("n_sw", 5.0e6))
    di_sw_0_RE = float(np.sqrt(M_P / (MU0 * n_sw * E_Q * E_Q)) / R_E_M)

    ys = np.linspace(-R_dom, R_dom, ny)
    zs = np.linspace(-R_dom, R_dom, nz)
    YY, ZZ = np.meshgrid(ys, zs, indexing="ij")
    st = mp.upstream_states_on_mp(YY, ZZ, psi_rad, B_imf, **plasma_kwargs)
    E_opt, a_opt, _, _ = local_optimal_orientation_grid(
        st["B1_1"], st["B1_2"], st["B2_1"], st["B2_2"],
        st["n1"], st["n2"], st["beta1"], st["beta2"],
        st["v1_1"], st["v1_2"], st["theta_s"],
        n_ang=n_ang, R0=R0, use_dia=False, use_shear=False,
        kappa_dia=kappa_dia, smooth_dia=smooth_dia, compressible=compressible
    )
    t3d = np.cos(a_opt)[..., None] * st["e1"] + np.sin(a_opt)[..., None] * st["e2"]
    J_mp = np.cross(st["ev"], st["B1_vec"] - st["B2_vec"])
    t3d[np.sum(t3d * (-J_mp), axis=-1) < 0.0] *= -1.0
    ty_grid = np.ascontiguousarray(t3d[:, :, 1])
    tz_grid = np.ascontiguousarray(t3d[:, :, 2])

    seeds = [(0.0, z0) for z0 in np.linspace(-R_dom + 0.35, R_dom - 0.35, n_seed)]
    n_flank = max(15, n_seed // 4)
    for y_fl in (-5.0, 5.0):
        z_lim = np.sqrt(max(0.0, (R_dom - 0.35) ** 2 - y_fl ** 2))
        for z0 in np.linspace(-z_lim, z_lim, n_flank):
            seeds.append((y_fl, z0))

    max_steps = int(np.ceil(2.8 * R_dom / ds_str))
    eval_base_kw = dict(
        R0=R0, use_dia=True, use_shear=True, kappa_dia=kappa_dia, smooth_dia=smooth_dia,
        compressible=compressible, ell_supp=0.0, di_scale=1.0, n_sub=2, **plasma_kwargs
    )

    # Evaluate every streamline ONCE at n_sub=2 to obtain exact base profiles (E_gated, di_0, ds)
    curves = []
    best_Lambda0 = 0.0
    best_L_elig = 0.0
    best_z_crit = 0.0
    best_phi_M2 = 0.0
    for (ys_0, zs_0) in seeds:
        pts = _trace_one_streamline_rk4(ys_0, zs_0, ys, zs, ty_grid, tz_grid, mp.R_MP, R_dom, ds_str, max_steps)
        if len(pts) < 4:
            continue
        ev = evaluate_curve_exact(mp, pts, psi_rad, B_imf, **eval_base_kw)
        if ev["phi_static_kV"] > best_phi_M2:
            best_phi_M2 = ev["phi_static_kV"]
        Eg = ev["E_gated"]
        di0 = ev["di_arr_RE"]
        ds = ev["ds_RE"]
        zm = float(np.mean(pts[:, 2]))
        curves.append((Eg, di0, ds, zm))
        cur_ell = 0.0
        cur_L = 0.0
        for k in range(len(Eg)):
            if Eg[k] > 0.0 and di0[k] > 0.0:
                cur_ell += ds[k] / di0[k]
                cur_L += ds[k]
                if cur_ell > best_Lambda0:
                    best_Lambda0 = cur_ell
                    best_L_elig = cur_L
                    best_z_crit = zm
            else:
                cur_ell = 0.0
                cur_L = 0.0

    lam_thm1 = float(best_Lambda0 / max(ell_supp, 1e-12))

    def _max_phi_at_scale(dscl):
        best_phi = 0.0
        best_Lact = 0.0
        best_zm = 0.0
        for (Eg, di0, ds, zm) in curves:
            phi_c = 0.0
            L_act = 0.0
            ell_acc = 0.0
            for k in range(len(Eg)):
                if Eg[k] > 0.0 and di0[k] > 0.0:
                    d_ell = ds[k] / (di0[k] * dscl)
                    if ell_supp <= 0.0 or ell_acc >= ell_supp:
                        fa = 1.0
                    elif ell_acc + d_ell > ell_supp:
                        fa = (ell_acc + d_ell - ell_supp) / d_ell
                    else:
                        fa = 0.0
                    ell_acc += d_ell
                    if fa > 0.0:
                        phi_c += fa * Eg[k] * (ds[k] * R_E_M) * 1e-3
                        L_act += fa * ds[k]
                else:
                    ell_acc = 0.0
            if phi_c > best_phi:
                best_phi = phi_c
                best_Lact = L_act
                best_zm = zm
        return best_phi, best_Lact, best_zm

    lam_bisect = lam_thm1
    phi_below = 0.0
    phi_above = 0.0
    if verify_bisection and lam_thm1 > 0.0:
        lo = 0.90 * lam_thm1
        hi = 1.10 * lam_thm1
        for _ in range(32):
            mid = 0.5 * (lo + hi)
            pm, _, _ = _max_phi_at_scale(mid)
            if pm > 0.0:
                lo = mid
            else:
                hi = mid
        lam_bisect = 0.5 * (lo + hi)
        # Independent cross-check directly through solve_all_static_models just below/above threshold
        r_lo = solve_all_static_models(
            mp, psi_rad, B_imf, ny=ny, nz=nz, R_dom=R_dom,
            n_ang=n_ang, n_seed=n_seed, ds_str=ds_str,
            R0=R0, kappa_dia=kappa_dia, smooth_dia=smooth_dia, compressible=compressible,
            ell_supp=ell_supp, di_scale=0.995 * lam_bisect, **plasma_kwargs
        )
        r_hi = solve_all_static_models(
            mp, psi_rad, B_imf, ny=ny, nz=nz, R_dom=R_dom,
            n_ang=n_ang, n_seed=n_seed, ds_str=ds_str,
            R0=R0, kappa_dia=kappa_dia, smooth_dia=smooth_dia, compressible=compressible,
            ell_supp=ell_supp, di_scale=1.005 * lam_bisect, **plasma_kwargs
        )
        phi_below = float(r_lo["eval_M3"]["phi_coupled_kV"])
        phi_above = float(r_hi["eval_M3"]["phi_coupled_kV"])

    R_over_di_sw_crit = float((mp.R_MP / di_sw_0_RE) / max(lam_bisect, 1e-12))
    R_over_di_eff_crit = float(ell_supp * mp.R_MP / max(best_L_elig, 1e-12))

    sweep_out = []
    if di_scales_sweep is not None:
        phi1, _, _ = _max_phi_at_scale(1.0)
        for dscl in di_scales_sweep:
            dscl_f = float(dscl)
            pc, la, zm = _max_phi_at_scale(dscl_f)
            sweep_out.append({
                "di_scale": round(dscl_f, 3),
                "R_MP_over_di_sw": round((mp.R_MP / di_sw_0_RE) / dscl_f, 2),
                "R_MP_over_di_eff": round((mp.R_MP / (best_L_elig / max(best_Lambda0, 1e-12))) / dscl_f, 2),
                "Phi_M2_kV": round(best_phi_M2, 2),
                "Phi_M3_kV": round(pc, 3),
                "Phi_M3_over_M3_di1": round(pc / max(phi1, 1e-12), 4),
                "L_active_RE": round(la, 2),
                "mean_z_M3_RE": round(zm, 2),
            })

    return {
        "di_sw_0_RE": round(float(di_sw_0_RE), 6),
        "R_MP_over_di_sw_Earth": round(float(mp.R_MP / di_sw_0_RE), 2),
        "Lambda0_max": round(float(best_Lambda0), 3),
        "L_elig_max_RE": round(float(best_L_elig), 3),
        "di_eff_0_RE": round(float(best_L_elig / max(best_Lambda0, 1e-12)), 6),
        "di_scale_crit_thm1": round(float(lam_thm1), 4),
        "di_scale_crit_bisect": round(float(lam_bisect), 4),
        "R_MP_over_di_sw_crit": round(float(R_over_di_sw_crit), 2),
        "R_MP_over_di_eff_crit": round(float(R_over_di_eff_crit), 2),
        "Phi_at_0p995_crit_kV": round(float(phi_below), 4),
        "Phi_at_1p005_crit_kV": round(float(phi_above), 4),
        "mean_z_crit_RE": round(float(best_z_crit), 2),
        "sweep": sweep_out,
    }


def curve_rms_distance(pts_a, pts_b):
    """Symmetric point-to-curve RMS distance [R_E] between two 3D curves (restricted to dayside)."""
    if len(pts_a) < 2 or len(pts_b) < 2:
        return np.nan
    d_ab = np.min(np.linalg.norm(pts_a[:, None, :] - pts_b[None, :, :], axis=-1), axis=1)
    d_ba = np.min(np.linalg.norm(pts_b[:, None, :] - pts_a[None, :, :], axis=-1), axis=1)
    return float(np.sqrt(0.5 * (np.mean(d_ab ** 2) + np.mean(d_ba ** 2))))


def curve_subsolar_rms_distance(pts_a, pts_b, r_max=11.0):
    """Symmetric RMS distance [R_E] over the central dayside region sqrt(y^2+z^2) <= r_max."""
    if len(pts_a) < 2 or len(pts_b) < 2:
        return np.nan
    ma = (pts_a[:, 1] ** 2 + pts_a[:, 2] ** 2) <= r_max ** 2
    mb = (pts_b[:, 1] ** 2 + pts_b[:, 2] ** 2) <= r_max ** 2
    pa = pts_a[ma] if np.sum(ma) >= 2 else pts_a
    pb = pts_b[mb] if np.sum(mb) >= 2 else pts_b
    return curve_rms_distance(pa, pb)


def curve_sym_rms_distance(pts_a, pts_b, psi_rad=0.0, r_max=11.0):
    """
    Symmetry-reduced dayside RMS distance [R_E]:
    At zero dipole tilt (psi=0) with B_x_IMF=0, the magnetosphere-sheath system has
    exact 180-deg rotational symmetry R_180(x, y, z) = (x, -y, -z) mapping N and S
    degenerate twin streamlines onto each other. Taking min(d(A, B), d(A, R_180(B)))
    at psi=0 cleanly separates genuine topological shifts from N/S mirror-twin flips.
    """
    d_raw = curve_subsolar_rms_distance(pts_a, pts_b, r_max=r_max)
    if abs(psi_rad) >= 1e-6 or len(pts_b) < 2:
        return d_raw
    pts_b_flip = pts_b.copy()
    pts_b_flip[:, 1] = -pts_b_flip[:, 1]
    pts_b_flip[:, 2] = -pts_b_flip[:, 2]
    d_flip = curve_subsolar_rms_distance(pts_a, pts_b_flip, r_max=r_max)
    return float(min(d_raw, d_flip))


# =============================================================================
# 4. Theorem 0 Demo: Unconstrained DP Zig-Zag Pathology vs. Well-Posed Foliation
# =============================================================================
@njit(cache=True)
def unconstrained_dp_zigzag_demo(
    ys, zs, valid_mask, R_MP, e1, e2,
    B1_1, B1_2, B2_1, B2_2, n1, n2, beta1, beta2, v1_1, v1_2, theta_s,
    max_slope=2.0, R0=0.1,
):
    """Demonstrates Theorem 0: unconstrained max int E(x,t) ds diverges linearly with max_slope."""
    ny, nz = len(ys), len(zs)
    dy, dz = ys[1] - ys[0], zs[1] - zs[0]
    k_step = max(1, int(np.ceil(max_slope * dy / dz)))
    dp = np.zeros((ny, nz))
    for i in range(ny - 1, 0, -1):
        for j in range(nz):
            k_lo = max(0, j - k_step)
            k_hi = min(nz - 1, j + k_step)
            for k in range(k_lo, k_hi + 1):
                if not (valid_mask[i, j] and valid_mask[i - 1, k]):
                    if dp[i, j] > dp[i - 1, k]:
                        dp[i - 1, k] = dp[i, j]
                    continue
                ya, yb = ys[i], ys[i - 1]
                za, zb = zs[j], zs[k]
                xa = R_MP - 0.5 * (ya * ya + za * za) / R_MP
                xb = R_MP - 0.5 * (yb * yb + zb * zb) / R_MP
                drx, dry, drz = xb - xa, yb - ya, zb - za
                ds_re = np.sqrt(drx * drx + dry * dry + drz * drz)
                tx, ty, tz = drx / ds_re, dry / ds_re, drz / ds_re
                ca = tx * 0.5 * (e1[i, j, 0] + e1[i - 1, k, 0]) + ty * 0.5 * (e1[i, j, 1] + e1[i - 1, k, 1]) + tz * 0.5 * (e1[i, j, 2] + e1[i - 1, k, 2])
                sa = tx * 0.5 * (e2[i, j, 0] + e2[i - 1, k, 0]) + ty * 0.5 * (e2[i, j, 1] + e2[i - 1, k, 1]) + tz * 0.5 * (e2[i, j, 2] + e2[i - 1, k, 2])
                nt = np.sqrt(ca * ca + sa * sa)
                if nt > 1e-12:
                    ca /= nt; sa /= nt
                Em, _, _, _ = local_kinetic_rate_scalar(
                    0.5 * (B1_1[i, j] + B1_1[i - 1, k]), 0.5 * (B1_2[i, j] + B1_2[i - 1, k]),
                    0.5 * (B2_1[i, j] + B2_1[i - 1, k]), 0.5 * (B2_2[i, j] + B2_2[i - 1, k]),
                    0.5 * (n1[i, j] + n1[i - 1, k]), 0.5 * (n2[i, j] + n2[i - 1, k]),
                    0.5 * (beta1[i, j] + beta1[i - 1, k]), 0.5 * (beta2[i, j] + beta2[i - 1, k]),
                    0.5 * (v1_1[i, j] + v1_1[i - 1, k]), 0.5 * (v1_2[i, j] + v1_2[i - 1, k]),
                    0.5 * (theta_s[i, j] + theta_s[i - 1, k]),
                    ca, sa, R0, False, False, 1.0, False, False
                )
                val = dp[i, j] + Em * ds_re * R_E_M * 1e-3
                if val > dp[i - 1, k]:
                    dp[i - 1, k] = val
    return float(np.max(dp[0]))


# =============================================================================
# 5. Model 4: Time-Dependent 3D X-Line Spreading (4a: 1D Front ODE, 4b: 2D PDE)
# =============================================================================
def precompute_clock_table(
    mp, clock_deg_nodes, psi_rad=0.0, B_imf_mag=5.0,
    ny=81, nz=81, R_dom=12.5, n_ang=120, n_seed=81, ds_str=0.15,
    R0=0.1, kappa_dia=1.0, smooth_dia=False, compressible=False,
    ell_supp=10.0, di_scale=1.0, L_cs_over_di=3.0, eta_e=0.80,
    n_s_grid=240, psi0_hemisphere="auto", **plasma_kwargs,
):
    """Precompute exact equilibrium coupled streamlines on a clock-angle table."""
    table_data = []
    for c_deg in clock_deg_nodes:
        th = np.deg2rad(c_deg)
        B_imf = np.array([0.0, B_imf_mag * np.sin(th), B_imf_mag * np.cos(th)])
        res = solve_all_static_models(
            mp, psi_rad, B_imf, ny=ny, nz=nz, R_dom=R_dom,
            n_ang=n_ang, n_seed=n_seed, ds_str=ds_str,
            R0=R0, kappa_dia=kappa_dia, smooth_dia=smooth_dia, compressible=compressible,
            ell_supp=ell_supp, di_scale=di_scale,
            L_cs_over_di=L_cs_over_di, eta_e=eta_e,
            psi0_hemisphere=psi0_hemisphere, **plasma_kwargs
        )
        ev3 = res["eval_M3"]
        ev2 = res["eval_M2"]
        L_tot = max(ev3["L_total_RE"], 1e-6)
        s_u = np.linspace(0.0, L_tot, n_s_grid + 1)
        s_mid = 0.5 * (s_u[:-1] + s_u[1:])
        ds_cell_RE = L_tot / n_s_grid
        E_g = np.interp(s_mid, ev3["s_arr_RE"], ev3["E_gated"])
        di_re = np.interp(s_mid, ev3["s_arr_RE"], ev3["di_arr_RE"])
        ve = np.interp(s_mid, ev3["s_arr_RE"], ev3["v_e_arr"])
        vi = np.interp(s_mid, ev3["s_arr_RE"], ev3["v_i_arr"])
        s_nodes = np.concatenate([[0.0], np.cumsum(ev3["ds_RE"])])
        x_mid = np.interp(s_mid, s_nodes, ev3["pts_sub"][:, 0])
        y_mid = np.interp(s_mid, s_nodes, ev3["pts_sub"][:, 1])
        z_mid = np.interp(s_mid, s_nodes, ev3["pts_sub"][:, 2])
        table_data.append({
            "clk": float(c_deg),
            "L_tot": L_tot,
            "ds_RE": ds_cell_RE,
            "E_g": E_g,
            "di_RE": di_re,
            "ve_RE_s": ve / R_E_M,
            "vi_RE_s": vi / R_E_M,
            "xyz": np.stack([x_mid, y_mid, z_mid], axis=-1),
            "phi_stat_kV": ev3["phi_coupled_kV"],
            "phi_M2_kV": ev2["phi_static_kV"],
            "L_stat_act_RE": ev3["L_active_RE"],
            "mean_v_kms": ev3["mean_v_spread_kms"],
        })
    return np.asarray(clock_deg_nodes, dtype=float), table_data


def run_dynamic_spreading_from_table(
    clk_table, table_data, t_arr_s, clock_deg_arr,
    ell_supp=10.0,
    tau_onset_s=60.0,
    L_seed_di=2.0,
    init_fully_active=True,
    transverse_coherence_RE=2.5,
    speed_scale=1.0,
):
    """
    Model 4a: Exact sub-cell free-boundary front-tracking ODE along the evolving
    coupled optimal ridge Gamma_*(t) under solar-wind driving clock_deg_arr(t).
    """
    nt = len(t_arr_s)
    n_s_grid = len(table_data[0]["E_g"])
    pair_dist = [
        curve_rms_distance(table_data[i]["xyz"], table_data[i + 1]["xyz"])
        for i in range(len(table_data) - 1)
    ]

    def get_snapshot(c_deg):
        if len(clk_table) == 1:
            return table_data[0]
        idx = int(np.searchsorted(clk_table, c_deg))
        if idx == 0:
            return table_data[0]
        if idx >= len(clk_table):
            return table_data[-1]
        c0, c1 = clk_table[idx - 1], clk_table[idx]
        w = (c_deg - c0) / max(c1 - c0, 1e-12)
        d0, d1 = table_data[idx - 1], table_data[idx]
        if pair_dist[idx - 1] > transverse_coherence_RE:
            return d0 if w < 0.5 else d1
        return {
            "clk": c_deg,
            "L_tot": (1.0 - w) * d0["L_tot"] + w * d1["L_tot"],
            "ds_RE": (1.0 - w) * d0["ds_RE"] + w * d1["ds_RE"],
            "E_g": (1.0 - w) * d0["E_g"] + w * d1["E_g"],
            "di_RE": (1.0 - w) * d0["di_RE"] + w * d1["di_RE"],
            "ve_RE_s": (1.0 - w) * d0["ve_RE_s"] + w * d1["ve_RE_s"],
            "vi_RE_s": (1.0 - w) * d0["vi_RE_s"] + w * d1["vi_RE_s"],
            "xyz": (1.0 - w) * d0["xyz"] + w * d1["xyz"],
            "phi_stat_kV": (1.0 - w) * d0["phi_stat_kV"] + w * d1["phi_stat_kV"],
            "phi_M2_kV": (1.0 - w) * d0["phi_M2_kV"] + w * d1["phi_M2_kV"],
            "L_stat_act_RE": (1.0 - w) * d0["L_stat_act_RE"] + w * d1["L_stat_act_RE"],
        }

    snap0 = get_snapshot(clock_deg_arr[0])
    a = np.where(snap0["E_g"] > 0.0, 1.0, 0.0) if init_fully_active else np.zeros(n_s_grid)
    prev_xyz = snap0["xyz"].copy()
    # Per-cell onset timer so EVERY disconnected eligible segment nucleates independently!
    onset_timer = np.zeros(n_s_grid)

    phi_dyn = np.zeros(nt)
    phi_stat = np.zeros(nt)
    phi_M2 = np.zeros(nt)
    L_dyn_act = np.zeros(nt)
    L_stat_act = np.zeros(nt)

    for it in range(nt):
        snap = get_snapshot(clock_deg_arr[it])
        E_g = snap["E_g"]
        di_re = snap["di_RE"]
        ds_re = snap["ds_RE"]
        ds_m = ds_re * R_E_M
        elig = E_g > 0.0

        if it > 0:
            dt = t_arr_s[it] - t_arr_s[it - 1]
            # True transverse coherence check: closest-point perpendicular distance to previous ridge
            # (invariant to arc-length reparameterization; detaches ONLY on genuine topological jumps!)
            d_idx = np.linalg.norm(snap["xyz"] - prev_xyz, axis=-1)
            if float(np.max(d_idx)) > transverse_coherence_RE:
                d_perp = np.min(np.linalg.norm(snap["xyz"][:, None, :] - prev_xyz[None, :, :], axis=-1), axis=1)
            else:
                d_perp = d_idx
            a = np.where(d_perp <= transverse_coherence_RE, a, 0.0)
            a = np.where(elig, a, 0.0)
            onset_timer = np.where((d_perp <= transverse_coherence_RE) & elig, onset_timer, 0.0)

            # First: spread all currently active intervals within their eligible domains
            new_a = a.copy()
            ve_arr = snap["ve_RE_s"] * speed_scale
            vi_arr = snap["vi_RE_s"] * speed_scale
            k = 0
            while k < n_s_grid:
                if a[k] <= 1e-9:
                    k += 1
                    continue
                k_start = k
                while k < n_s_grid and a[k] > 1e-9:
                    k += 1
                k_end = k - 1
                if k_start == k_end:
                    s_mc = (k_start + 0.5) * ds_re
                    s_L = s_mc - 0.5 * a[k_start] * ds_re
                    s_R = s_mc + 0.5 * a[k_start] * ds_re
                else:
                    s_L = (k_start + 1.0 - a[k_start]) * ds_re
                    s_R = (k_end + a[k_end]) * ds_re

                def speed_at(s_pos, arr):
                    idx_f = np.clip(s_pos / ds_re - 0.5, 0.0, n_s_grid - 1.0)
                    i0 = int(np.floor(idx_f))
                    i1 = min(n_s_grid - 1, i0 + 1)
                    fr = idx_f - i0
                    return (1.0 - fr) * arr[i0] + fr * arr[i1]

                v_L1 = speed_at(s_L, vi_arr)
                v_L2 = speed_at(max(0.0, s_L - 0.5 * dt * v_L1), vi_arr)
                s_L_new = max(0.0, s_L - dt * v_L2)

                v_R1 = speed_at(s_R, ve_arr)
                v_R2 = speed_at(min(snap["L_tot"], s_R + 0.5 * dt * v_R1), ve_arr)
                s_R_new = min(snap["L_tot"], s_R + dt * v_R2)

                for kb in range(k_start - 1, -1, -1):
                    if not elig[kb]:
                        s_L_new = max(s_L_new, (kb + 1.0) * ds_re)
                        break
                for kb in range(k_end + 1, n_s_grid):
                    if not elig[kb]:
                        s_R_new = min(s_R_new, kb * ds_re)
                        break

                i_lo = max(0, int(np.floor(s_L_new / ds_re)))
                i_hi = min(n_s_grid - 1, int(np.floor(s_R_new / ds_re)))
                for kr in range(i_lo, i_hi + 1):
                    if elig[kr]:
                        ov = max(0.0, min((kr + 1.0) * ds_re, s_R_new) - max(kr * ds_re, s_L_new))
                        new_a[kr] = max(new_a[kr], min(1.0, ov / ds_re))
            a = np.where(elig, new_a, 0.0)

            # Second: check EVERY maximal contiguous eligible segment; if completely inactive,
            # advance its onset timer and nucleate at its local peak E_g once timer >= tau_onset_s!
            ke = 0
            while ke < n_s_grid:
                if not elig[ke]:
                    ke += 1
                    continue
                ke_s = ke
                while ke < n_s_grid and elig[ke]:
                    ke += 1
                ke_e = ke - 1
                if np.max(a[ke_s:ke_e + 1]) < 1e-6:
                    onset_timer[ke_s:ke_e + 1] += dt
                    if np.max(onset_timer[ke_s:ke_e + 1]) >= tau_onset_s:
                        k0 = ke_s + int(np.argmax(E_g[ke_s:ke_e + 1]))
                        half_seed = 0.5 * L_seed_di * di_re[k0]
                        s_cent = (np.arange(ke_s, ke_e + 1) + 0.5) * ds_re
                        s0 = (k0 + 0.5) * ds_re
                        ov = np.maximum(0.0, np.minimum(s_cent + 0.5 * ds_re, s0 + half_seed) - np.maximum(s_cent - 0.5 * ds_re, s0 - half_seed))
                        a[ke_s:ke_e + 1] = np.clip(ov / ds_re, 0.0, 1.0)
                        onset_timer[ke_s:ke_e + 1] = 0.0
                else:
                    onset_timer[ke_s:ke_e + 1] = 0.0

        prev_xyz = snap["xyz"].copy()

        # Instantaneous Huang-Liu finite-length voltage along the active segments
        phi_t = 0.0
        L_act_t = 0.0
        ell_acc = 0.0
        for k in range(n_s_grid):
            if a[k] > 1e-9 and elig[k] and di_re[k] > 0.0:
                ds_occ = a[k] * ds_re
                d_ell = ds_occ / di_re[k]
                if ell_supp <= 0.0:
                    f_act = 1.0
                elif ell_acc >= ell_supp:
                    f_act = 1.0
                elif ell_acc + d_ell > ell_supp:
                    f_act = (ell_acc + d_ell - ell_supp) / d_ell
                else:
                    f_act = 0.0
                ell_acc += d_ell
                if f_act > 0.0:
                    phi_t += f_act * a[k] * E_g[k] * ds_m * 1e-3
                    L_act_t += f_act * ds_occ
            else:
                ell_acc = 0.0

        phi_dyn[it] = phi_t
        phi_stat[it] = snap["phi_stat_kV"]
        phi_M2[it] = snap["phi_M2_kV"]
        L_dyn_act[it] = L_act_t
        L_stat_act[it] = snap["L_stat_act_RE"]

    psi_dyn_MWb = float(np.trapezoid(phi_dyn, t_arr_s) * 1e-3)
    psi_stat_MWb = float(np.trapezoid(phi_stat, t_arr_s) * 1e-3)
    psi_M2_MWb = float(np.trapezoid(phi_M2, t_arr_s) * 1e-3)
    return {
        "t_s": t_arr_s,
        "clock_deg": clock_deg_arr,
        "phi_dyn_kV": phi_dyn,
        "phi_stat_kV": phi_stat,
        "phi_M2_kV": phi_M2,
        "L_dyn_act_RE": L_dyn_act,
        "L_stat_act_RE": L_stat_act,
        "psi_dyn_MWb": psi_dyn_MWb,
        "psi_stat_MWb": psi_stat_MWb,
        "psi_M2_MWb": psi_M2_MWb,
        "flux_ratio_dyn_stat": psi_dyn_MWb / max(psi_stat_MWb, 1e-12),
        "flux_ratio_dyn_M2": psi_dyn_MWb / max(psi_M2_MWb, 1e-12),
    }


@njit(cache=True)
def _step_2d_spreading_pde(u, elig, vx_e, vy_e, vx_i, vy_i, dy, dz, dt, decay_rate):
    """Independent 2D magnetopause-manifold upwind Hamilton-Jacobi spreading PDE step."""
    ny, nz = u.shape
    un = u.copy()
    for i in range(1, ny - 1):
        for j in range(1, nz - 1):
            if not elig[i, j]:
                un[i, j] = u[i, j] * np.exp(-decay_rate * dt)
                continue
            dudx_e = (u[i, j] - u[i - 1, j]) / dy if vx_e[i, j] > 0.0 else (u[i + 1, j] - u[i, j]) / dy
            dudy_e = (u[i, j] - u[i, j - 1]) / dz if vy_e[i, j] > 0.0 else (u[i, j + 1] - u[i, j]) / dz
            g1 = max(0.0, -(vx_e[i, j] * dudx_e + vy_e[i, j] * dudy_e))

            dudx_i = (u[i, j] - u[i - 1, j]) / dy if vx_i[i, j] > 0.0 else (u[i + 1, j] - u[i, j]) / dy
            dudy_i = (u[i, j] - u[i, j - 1]) / dz if vy_i[i, j] > 0.0 else (u[i, j + 1] - u[i, j]) / dz
            g2 = max(0.0, -(vx_i[i, j] * dudx_i + vy_i[i, j] * dudy_i))

            un[i, j] = min(1.0, max(0.0, u[i, j] + dt * max(g1, g2)))
    return un


def resample_clock_table(clk_table, table_data, n_s_grid):
    """Resample an existing clock-angle table onto a new arc-length grid size n_s_grid."""
    out = []
    for d in table_data:
        L_tot = d["L_tot"]
        n_old = len(d["E_g"])
        s_old = (np.arange(n_old) + 0.5) * d["ds_RE"]
        s_new = (np.arange(n_s_grid) + 0.5) * (L_tot / n_s_grid)
        xyz_new = np.stack([
            np.interp(s_new, s_old, d["xyz"][:, c]) for c in range(3)
        ], axis=-1)
        out.append({
            "clk": d["clk"],
            "L_tot": L_tot,
            "ds_RE": L_tot / n_s_grid,
            "E_g": np.interp(s_new, s_old, d["E_g"]),
            "di_RE": np.interp(s_new, s_old, d["di_RE"]),
            "ve_RE_s": np.interp(s_new, s_old, d["ve_RE_s"]),
            "vi_RE_s": np.interp(s_new, s_old, d["vi_RE_s"]),
            "xyz": xyz_new,
            "phi_stat_kV": d["phi_stat_kV"],
            "phi_M2_kV": d["phi_M2_kV"],
            "L_stat_act_RE": d["L_stat_act_RE"],
            "mean_v_kms": d["mean_v_kms"],
        })
    return np.asarray(clk_table, dtype=float), out


def precompute_2d_pde_table(
    mp, psi_rad=0.0, B_imf_mag=5.0,
    ny=51, nz=51, R_dom=12.5,
    R0=0.1, kappa_dia=1.0, ell_supp=10.0, di_scale=1.0,
    L_cs_over_di=3.0, eta_e=0.80, psi0_hemisphere="auto", **plasma_kwargs,
):
    """Precompute the 37-node 2D manifold spreading PDE operator table once."""
    ys = np.linspace(-R_dom, R_dom, ny)
    zs = np.linspace(-R_dom, R_dom, nz)
    YY, ZZ = np.meshgrid(ys, zs, indexing="ij")
    valid = (YY ** 2 + ZZ ** 2) <= (R_dom ** 2 + 1e-9)

    clk_table = np.linspace(0.0, 180.0, 37)
    tbl = []
    for c_deg in clk_table:
        th = np.deg2rad(c_deg)
        B_imf = np.array([0.0, B_imf_mag * np.sin(th), B_imf_mag * np.cos(th)])
        res = solve_all_static_models(
            mp, psi_rad, B_imf, ny=ny, nz=nz, R_dom=R_dom,
            n_ang=90, n_seed=61, ds_str=0.18,
            R0=R0, kappa_dia=kappa_dia, ell_supp=ell_supp, di_scale=di_scale,
            L_cs_over_di=L_cs_over_di, eta_e=eta_e,
            psi0_hemisphere=psi0_hemisphere, **plasma_kwargs
        )
        st = res["state"]
        E_opt, a_opt, _, _ = local_optimal_orientation_grid(
            st["B1_1"], st["B1_2"], st["B2_1"], st["B2_2"],
            st["n1"], st["n2"], st["beta1"], st["beta2"],
            st["v1_1"], st["v1_2"], st["theta_s"],
            n_ang=72, R0=R0, use_dia=True, use_shear=True, kappa_dia=kappa_dia
        )
        E_opt = np.where(valid, E_opt, 0.0)
        elig = E_opt > 0.0
        J_mp = np.cross(st["ev"], st["B1_vec"] - st["B2_vec"])
        vx_e = np.zeros((ny, nz))
        vy_e = np.zeros((ny, nz))
        vx_i = np.zeros((ny, nz))
        vy_i = np.zeros((ny, nz))
        for i in range(ny):
            for j in range(nz):
                if not elig[i, j]:
                    continue
                ca, sa = np.cos(a_opt[i, j]), np.sin(a_opt[i, j])
                t3 = ca * st["e1"][i, j] + sa * st["e2"][i, j]
                if np.dot(t3, -J_mp[i, j]) < 0.0:
                    t3 = -t3
                ve, vi = local_spreading_speeds_scalar(
                    st["B1_1"][i, j], st["B1_2"][i, j], st["B2_1"][i, j], st["B2_2"][i, j],
                    st["n1"][i, j], st["n2"][i, j], ca, sa, L_cs_over_di, eta_e
                )
                vx_e[i, j] = (ve / R_E_M) * t3[1]
                vy_e[i, j] = (ve / R_E_M) * t3[2]
                vx_i[i, j] = -(vi / R_E_M) * t3[1]
                vy_i[i, j] = -(vi / R_E_M) * t3[2]
        tbl.append({"elig": elig, "E_opt": E_opt, "vx_e": vx_e, "vy_e": vy_e, "vx_i": vx_i, "vy_i": vy_i, "ev3": res["eval_M3"]})
    return {"ys": ys, "zs": zs, "clk_table": clk_table, "tbl": tbl}


def run_dynamic_spreading_2d_pde_from_table(
    pde_table, t_arr_s, clock_deg_arr,
    ell_supp=10.0, tau_onset_s=60.0, init_fully_active=True,
):
    """Run Model 4b 2D manifold upwind spreading PDE using a precomputed table."""
    ys = pde_table["ys"]
    zs = pde_table["zs"]
    ny, nz = len(ys), len(zs)
    dy, dz = ys[1] - ys[0], zs[1] - zs[0]
    clk_table = pde_table["clk_table"]
    tbl = pde_table["tbl"]

    def snap_2d(c_deg):
        idx = int(np.clip(np.round(c_deg / 5.0), 0, len(clk_table) - 1))
        return tbl[idx]

    nt = len(t_arr_s)
    s0 = snap_2d(clock_deg_arr[0])
    u = np.where(s0["elig"], 1.0, 0.0) if init_fully_active else np.zeros((ny, nz))
    phi_2d = np.zeros(nt)
    onset_t = 0.0

    for it in range(nt):
        sn = snap_2d(clock_deg_arr[it])
        if it > 0:
            dt = t_arr_s[it] - t_arr_s[it - 1]
            vmax = max(
                float(np.max(np.abs(sn["vx_e"]) + np.abs(sn["vy_e"]))),
                float(np.max(np.abs(sn["vx_i"]) + np.abs(sn["vy_i"]))),
                1e-6,
            )
            n_sub = max(1, int(np.ceil(2.5 * vmax * dt / min(dy, dz))))
            dt_sub = dt / n_sub
            for _ in range(n_sub):
                u = _step_2d_spreading_pde(
                    u, sn["elig"], sn["vx_e"], sn["vy_e"], sn["vx_i"], sn["vy_i"],
                    dy, dz, dt_sub, decay_rate=1.0 / 20.0
                )
            ev3_chk = sn["ev3"]
            m_chk = ev3_chk["mids"]
            ridge_max = 0.0
            for k in range(len(m_chk)):
                iy = int(np.clip(np.round((m_chk[k, 1] - ys[0]) / dy), 0, ny - 1))
                iz = int(np.clip(np.round((m_chk[k, 2] - zs[0]) / dz), 0, nz - 1))
                if u[iy, iz] > ridge_max:
                    ridge_max = u[iy, iz]
            if ridge_max < 0.15 and np.any(sn["elig"]):
                onset_t += dt
                if onset_t >= tau_onset_s:
                    k_pk = int(np.argmax(ev3_chk["E_gated"]))
                    iy = int(np.clip(np.round((m_chk[k_pk, 1] - ys[0]) / dy), 0, ny - 1))
                    iz = int(np.clip(np.round((m_chk[k_pk, 2] - zs[0]) / dz), 0, nz - 1))
                    u[max(0, iy - 1):min(ny, iy + 2), max(0, iz - 1):min(nz, iz + 2)] = 1.0
                    onset_t = 0.0
            else:
                onset_t = 0.0

        ev3 = sn["ev3"]
        mids = ev3["mids"]
        phi_t = 0.0
        ell_acc = 0.0
        for k in range(len(mids)):
            iy = int(np.clip(np.round((mids[k, 1] - ys[0]) / dy), 0, ny - 1))
            iz = int(np.clip(np.round((mids[k, 2] - zs[0]) / dz), 0, nz - 1))
            uk = u[iy, iz]
            if uk > 0.25 and ev3["E_gated"][k] > 0.0 and ev3["di_arr_RE"][k] > 0.0:
                ds_occ = ev3["ds_RE"][k] * min(1.0, uk)
                d_ell = ds_occ / ev3["di_arr_RE"][k]
                if ell_supp <= 0.0:
                    f_act = 1.0
                elif ell_acc >= ell_supp:
                    f_act = 1.0
                elif ell_acc + d_ell > ell_supp:
                    f_act = (ell_acc + d_ell - ell_supp) / d_ell
                else:
                    f_act = 0.0
                ell_acc += d_ell
                if f_act > 0.0:
                    phi_t += f_act * min(1.0, uk) * ev3["E_gated"][k] * (ev3["ds_RE"][k] * R_E_M) * 1e-3
            else:
                ell_acc = 0.0
        phi_2d[it] = phi_t

    return {
        "t_s": t_arr_s,
        "clock_deg": clock_deg_arr,
        "phi_2d_kV": phi_2d,
        "psi_2d_MWb": float(np.trapezoid(phi_2d, t_arr_s) * 1e-3),
    }


def run_dynamic_spreading_2d_pde(
    mp, t_arr_s, clock_deg_arr,
    psi_rad=0.0, B_imf_mag=5.0,
    ny=51, nz=51, R_dom=12.5,
    R0=0.1, kappa_dia=1.0, ell_supp=10.0, di_scale=1.0,
    L_cs_over_di=3.0, eta_e=0.80, tau_onset_s=60.0,
    init_fully_active=True, **plasma_kwargs,
):
    """Model 4b: Independent 2D manifold anisotropic upwind Hamilton-Jacobi spreading PDE."""
    pde_table = precompute_2d_pde_table(
        mp, psi_rad=psi_rad, B_imf_mag=B_imf_mag, ny=ny, nz=nz, R_dom=R_dom,
        R0=R0, kappa_dia=kappa_dia, ell_supp=ell_supp, di_scale=di_scale,
        L_cs_over_di=L_cs_over_di, eta_e=eta_e, **plasma_kwargs
    )
    return run_dynamic_spreading_2d_pde_from_table(
        pde_table, t_arr_s, clock_deg_arr,
        ell_supp=ell_supp, tau_onset_s=tau_onset_s, init_fully_active=init_fully_active
    )


# =============================================================================
# 6. Exact Closed-Form Analytical Theorem Evaluators (Theorems 1, 2, 3)
# =============================================================================
def theorem2_jump_threshold(E_high, L_high, E_low, L_low):
    """
    Theorem 2 (Exact First-Order Path-Jump Threshold):
    Given a shorter high-rate locus (E_high, L_high) and a longer lower-rate
    locus (E_low, L_low) with E_high > E_low > 0, L_low > L_high > 0, and
    E_high*L_high > E_low*L_low (so the static model selects the shorter high-rate locus):
    The finite-length coupled model jumps discontinuously to the longer locus at:
        L_supp_jump = (E_high * L_high - E_low * L_low) / (E_high - E_low) < L_high!
    """
    if E_high <= E_low or E_high * L_high <= E_low * L_low:
        return 0.0
    return (E_high * L_high - E_low * L_low) / (E_high - E_low)


def theorem3_step_flux_ratio(Da_T, eps_supp, eps_seed=0.0):
    """
    Theorem 3 (Exact Step-Response Dynamic Flux-Transfer Ratio — Balanced Optimum):
    For a uniform active locus of total length L_max held active for duration T,
    nucleating at the asymmetric balance site xi_0* = 1 - eta_e + (eta_e - 1/2)*eps_seed
    with seed length L_0 = eps_seed * L_max (eps_seed <= eps_supp) and spreading at
    total bidirectional speed v_tot = v_e + v_i (Damkohler number Da_T = v_tot*T/L_max,
    suppression ratio eps_supp = L_supp / L_max < 1):
      - Da_T <= d_low (= eps_supp - eps_seed):  0
      - d_low < Da_T < d_hi (= 1 - eps_seed):   (Da_T - d_low)^2 / [2 * Da_T * (1 - eps_supp)]
      - Da_T >= d_hi:                           1 - (1 + eps_supp - 2*eps_seed) / (2 * Da_T)
    """
    Da_T = np.asarray(Da_T, dtype=float)
    d_low = max(0.0, eps_supp - eps_seed)
    d_hi = max(0.0, 1.0 - eps_seed)
    if eps_supp >= 1.0:
        return np.zeros_like(Da_T)
    out = np.zeros_like(Da_T)
    m2 = (Da_T > d_low) & (Da_T < d_hi)
    m3 = Da_T >= d_hi
    out[m2] = ((Da_T[m2] - d_low) ** 2) / (2.0 * Da_T[m2] * (1.0 - eps_supp))
    out[m3] = 1.0 - (1.0 + eps_supp - 2.0 * eps_seed) / (2.0 * Da_T[m3])
    return out


def theorem3b_asymmetric_step_flux_ratio(Da_T, eps_supp, eps_seed=0.0, xi0=0.5, eta_e=0.80):
    """
    Corollary 3b (Exact Generalized Step-Response Ratio for Arbitrary Nucleation Site xi0
    and Asymmetric Electron/Ion Drift Partition eta_e = v_e / (v_e + v_i)):
    When a seed centered at fractional arc-length xi0 in [eps_seed/2, 1 - eps_seed/2]
    spreads leftward (ion-drift side) at (1 - eta_e)*v_tot and rightward (electron-drift
    side) at eta_e*v_tot, the two tips reach the locus walls at dimensionless times
      d_L = (xi0 - eps_seed/2) / (1 - eta_e),   d_R = (1 - xi0 - eps_seed/2) / eta_e.
    Setting d_1 = min(d_L, d_R), d_2 = max(d_L, d_R), sigma_rem = eta_e if d_L <= d_R
    else (1 - eta_e), and ell_1 = eps_seed + d_1:
      - If xi0 = xi0* = 1 - eta_e + (eta_e - 1/2)*eps_seed, then d_1 = d_2 = 1 - eps_seed
        and ell_1 = 1, recovering Theorem 3 as the strict global upper bound.
      - For any xi0 != xi0* (including symmetric subsolar nucleation xi0 = 0.5 under
        electron-dominated drift eta_e = 0.8), the fast tip saturates first and the slow
        tip governs [d_1, d_2], adding an exact deficit penalty:
          Delta F = -[(1 - sigma_rem)/(2*sigma_rem*(1 - eps_supp)*Da_T)] * (1 - ell_1)^2
        for Da_T >= d_2 (when ell_1 >= eps_supp).
    """
    Da_arr = np.atleast_1d(np.asarray(Da_T, dtype=float))
    if eps_supp >= 1.0:
        out = np.zeros_like(Da_arr)
        return float(out[0]) if np.ndim(Da_T) == 0 else out

    half = 0.5 * eps_seed
    xi_c = float(np.clip(xi0, half, 1.0 - half))
    d_L = (xi_c - half) / (1.0 - eta_e) if eta_e < 1.0 - 1e-12 else 1e30
    d_R = (1.0 - xi_c - half) / eta_e if eta_e > 1e-12 else 1e30
    if d_L <= d_R:
        d1, d2, sig = d_L, d_R, eta_e
    else:
        d1, d2, sig = d_R, d_L, 1.0 - eta_e
    ell1 = eps_seed + d1  # active length fraction when first tip hits wall

    def _ramp_pos_integral(u0, u1, val0, slope, thresh):
        if u1 <= u0:
            return 0.0
        a0 = val0 - thresh
        a1 = val0 + slope * (u1 - u0) - thresh
        if a1 <= 0.0:
            return 0.0
        if a0 >= 0.0:
            return 0.5 * (a0 + a1) * (u1 - u0)
        return (a1 * a1) / (2.0 * slope)

    out = np.zeros_like(Da_arr)
    for k, D in enumerate(Da_arr):
        if D <= 0.0:
            continue
        I1 = _ramp_pos_integral(0.0, min(D, d1), eps_seed, 1.0, eps_supp)
        I2 = _ramp_pos_integral(d1, min(D, d2), ell1, sig, eps_supp) if D > d1 else 0.0
        I3 = (1.0 - eps_supp) * (D - d2) if D > d2 else 0.0
        out[k] = (I1 + I2 + I3) / ((1.0 - eps_supp) * D)
    return float(out[0]) if np.ndim(Da_T) == 0 else out
