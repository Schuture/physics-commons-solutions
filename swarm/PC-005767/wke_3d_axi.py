"""Axisymmetric 3D (k_par, k_perp) kinetic wave-kinetic equation (WKE) solver.

Evolves the electrostatic Langmuir-wave spectrum W(k_par, k_perp, t) in full
axisymmetric 3D k-space (following Vafin et al. 2019 Sec. 2.2 & Appendix D,
retaining exact kinetic thermal-ion shielding Im[R(zeta_i)] in NLD), without
the 2D fixed-k_par projection.

Purpose:
  1. Directly verify that 3D NLD scatters wave energy from the narrow resonant
     sheet (k_par*c/omega_pe = 1, dk_par*c/omega_pe = 1e-6) down to |k| << omega_pe/c
     (both k_par << omega_pe/c and k_perp << omega_pe/c).
  2. Apply the subsonic MI threshold W/(n_e T_e) > C_thr * (|k| * lambda_D)^2 using
     the EXACT full 3D wavenumber |k|^2 = k_par^2 + k_perp^2 directly, testing
     whether the 2D WKE k_perp proxy accurately represents the true 3D condensate.
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_k, "2")

import time
import numpy as np
from scipy.special import wofz
import wke_blazar as wb


def build_nld_kernel_3d_axi(kp_f, kt_f, p, n_phi=24):
    """Build strictly skew-symmetric axisymmetric 3D kinetic NLD matrix K_ab.

    Accounts for symmetry W(-k_par, k_perp) = W(+k_par, k_perp) by averaging
    over both relative parallel signs s = +1 and s = -1 and azimuthal angle phi.
    """
    M = len(kp_f)
    kmag = np.sqrt(kp_f * kp_f + kt_f * kt_f)
    k2_all = kmag * kmag
    phi = np.linspace(0.0, np.pi, n_phi, endpoint=False) + np.pi / (2.0 * n_phi)
    cp = np.cos(phi)
    sqrt_a = np.sqrt(p["a"])
    pref = 0.5 * p["w_pe"] / p["nT_over_Ub"]
    tau = p["tau_T"]

    K = np.zeros((M, M), dtype=np.float64)
    for i in range(M - 1):
        kpa = kp_f[i]
        kta = kt_f[i]
        k2a = k2_all[i]
        sl = slice(i + 1, M)
        kpb = kp_f[sl]
        ktb = kt_f[sl]
        k2b = k2_all[sl]
        dk2 = k2b - k2a
        acc = np.zeros(M - i - 1, dtype=np.float64)
        for s in (1.0, -1.0):
            dot = kta * ktb[None, :] * cp[:, None] + s * kpa * kpb[None, :]
            cos2 = (dot * dot) / (k2a * k2b[None, :])
            q2 = (
                kta * kta + ktb[None, :] ** 2 - 2.0 * kta * ktb[None, :] * cp[:, None]
                + (kpb[None, :] - s * kpa) ** 2
            )
            q = np.sqrt(np.maximum(q2, 1e-30))
            zeta = sqrt_a * dk2[None, :] / q
            az = np.abs(zeta)
            imR = np.zeros_like(zeta)
            mk = (az > 1e-15) & (az < 10.0)
            if np.any(mk):
                zm = az[mk]
                g = 1.0 + zm * (1j * np.sqrt(np.pi) * wofz(zm))
                imR[mk] = np.sign(zeta[mk]) * (g / (tau + g)).imag
            acc += 0.5 * np.mean(cos2 * imR, axis=0)
        K[i, sl] = pref * acc
        K[sl, i] = -pref * acc
    return K


def run_wke_3d_axi(
    T_e_eV=1.0,
    n_e=1e-7,
    n_b=3e-22,
    gamma_b=4e6,
    with_coll=True,
    with_mi=False,
    mi_thr_mode="subsonic",
    mi_C_thr=3.0,
    mi_C_rate=1.0,
    mi_mode="shell_3d",   # "shell_3d", "tot_3d", "var_3d_VR12", or "baikov_3d_res"
    growth_model="vafin19",  # "vafin19" or "alawashra24"
    mi_k_target_lamD=0.15,
    mi_target_width=0.25,
    mi_sigma_ln=0.40,
    n_kpar=30,
    n_kperp=42,
    n_phi=24,
    kmin=1e-5,
    dk_res=1e-6,
    t_end=6e11,
    tol=1e-2,
    max_steps=80000,
):
    """Run axisymmetric 3D (k_par, k_perp) kinetic WKE using exact full 3D |k| in MI."""
    t0 = time.time()
    p = wb.make_void_params(n_e=n_e, T_e_eV=T_e_eV, n_b=n_b, gamma_b=gamma_b, with_coll=with_coll)

    kp_nonres = np.geomspace(kmin, 0.98, n_kpar - 1)
    kpar_1d = np.concatenate([kp_nonres, [1.0]])
    dkpar_1d = np.zeros(n_kpar)
    dkpar_1d[:-1] = kp_nonres * np.log(kp_nonres[1] / kp_nonres[0])
    dkpar_1d[-1] = dk_res

    kt = np.geomspace(1.0, 2000.0, 6000)
    wi_t = p["w_i0"] / (1.0 + kt**1.7)
    xt = wb.C_LIGHT / (kt * p["u_e"])
    wll_t = np.where(
        xt < 35.0,
        -p["w_pe"] * np.sqrt(np.pi / 8.0) * xt**3 * np.exp(-0.5 * np.minimum(xt, 35.0) ** 2),
        0.0,
    )
    k_ll_cut = float(kt[np.where(wi_t + wll_t < 0.0)[0][0]] * 1.15)
    kmax = max(k_ll_cut, (mi_k_target_lamD * 2.2) / p["ue_over_c"]) if with_mi else k_ll_cut
    kperp_1d = np.geomspace(kmin, kmax, n_kperp)
    dkperp_1d = kperp_1d * np.log(kperp_1d[1] / kperp_1d[0])

    KP, KT = np.meshgrid(kpar_1d, kperp_1d, indexing="ij")
    DKP, DKT = np.meshgrid(dkpar_1d, dkperp_1d, indexing="ij")
    kp_f = KP.ravel()
    kt_f = KT.ravel()
    dkp_f = DKP.ravel()
    dkt_f = DKT.ravel()
    kmag = np.sqrt(kp_f * kp_f + kt_f * kt_f)
    kmag_lamD = kmag * p["ue_over_c"]

    is_res = np.zeros((n_kpar, n_kperp), dtype=bool)
    is_res[-1, :] = True
    is_res_f = is_res.ravel()
    if growth_model == "alawashra24":
        kp_a24 = np.geomspace(1e-3, max(kmax, 120.0), 32)
        wi_a24_raw, _ = wb.compute_alawashra24_growth_max(kp_a24, n_e=n_e, n_b=n_b, angular_scale=1.0, n_gamma=160, n_theta=64)
        wi_1d = np.interp(np.log(np.maximum(kperp_1d, kp_a24[0])), np.log(kp_a24), wi_a24_raw)
        wi = np.where(is_res_f, np.repeat(wi_1d[None, :], n_kpar, axis=0).ravel(), 0.0)
    else:
        wi = np.where(is_res_f, p["w_i0"] / (1.0 + kt_f**1.7), 0.0)

    x = wb.C_LIGHT / (kmag * p["u_e"])
    wll = np.where(
        x < 35.0,
        -p["w_pe"] * np.sqrt(np.pi / 8.0) * x**3 * np.exp(-0.5 * np.minimum(x, 35.0) ** 2),
        0.0,
    )
    wc = p["w_c"]
    lin_damp = wll + wc

    scale_k = p["w_pe"] / wb.C_LIGHT
    w0 = (4.0 * np.pi * p["T_e"] * (kt_f * dkt_f * dkp_f) * (scale_k**3)) / p["U_b"]
    lw0 = np.log(np.maximum(w0, 1e-300))

    K = build_nld_kernel_3d_axi(kp_f, kt_f, p, n_phi=n_phi)
    t_build = time.time() - t0

    # Check skew-symmetry conservation residual
    rng = np.random.default_rng(0)
    w_chk = 10.0 ** rng.uniform(-10, -2, len(kp_f))
    wnl_chk = K @ w_chk
    nld_cons_err = float(abs(2.0 * np.sum(w_chk * wnl_chk)) / max(2.0 * np.sum(np.abs(w_chk * wnl_chk)), 1e-300))

    k_split_lamD = max(0.75 * mi_k_target_lamD, k_ll_cut * p["ue_over_c"])
    tgt_center = max(mi_k_target_lamD, 1.25 * k_split_lamD)
    tgt_raw = np.where(
        kmag_lamD >= k_split_lamD,
        np.exp(-0.5 * ((np.log(kmag_lamD) - np.log(tgt_center)) / mi_target_width) ** 2),
        0.0,
    )
    tgt_prof = tgt_raw / np.sum(tgt_raw)
    lnkm = np.log(kmag)
    shell_mat_3d = np.exp(-0.5 * ((lnkm[:, None] - lnkm[None, :]) / mi_sigma_ln) ** 2)

    key = (round(p["mu"], 2), round(p["tau_T"], 4))
    if key not in wb._MI_CACHE:
        wb._MI_CACHE[key] = wb.prebuild_mi_table(p["mu"], p["tau_T"])
    lw_grid, lg_tab, _ = wb._MI_CACHE[key]

    nb20 = n_b / 1e-20
    ne7 = n_e / 1e-7
    g6 = gamma_b / 1e6
    delta_baikov = 8.8e-8 * p["w_pe"] * (nb20 / (ne7 * g6)) ** (1.0 / 3.0)

    def apply_damp(lw_cur, dt_step):
        w_pre = np.exp(np.minimum(lw_cur, 100.0))
        lw_post = np.maximum(lw0, lw_cur + 2.0 * lin_damp * dt_step)
        w_post = np.exp(np.minimum(lw_post, 100.0))
        dw_lost = np.maximum(0.0, w_pre - w_post)
        den = np.abs(wll) + abs(wc)
        f_ll = np.where(den > 0.0, np.abs(wll) / np.where(den > 0.0, den, 1.0), 0.0)
        return lw_post, float(np.sum(dw_lost * f_ll)), float(np.sum(dw_lost * (1.0 - f_ll)))

    def apply_mi(lw_cur, dt_step):
        if not with_mi:
            return lw_cur, 0.0, 0.0
        w = np.exp(np.minimum(lw_cur, 100.0))
        src_mask = kmag_lamD < k_split_lamD
        if mi_mode == "shell_3d":
            w_band = (shell_mat_3d @ w) / p["nT_over_Ub"]
            if mi_thr_mode == "subsonic":
                w_thr_vec = mi_C_thr * (kmag_lamD * kmag_lamD)
            else:
                w_thr_vec = np.maximum(mi_C_thr * (kmag_lamD * kmag_lamD), 1.0 / p["mu"])
            act_sh = src_mask & (w_band > w_thr_vec) & (w > 1e-30 * max(float(np.sum(w)), 1e-300))
            if not np.any(act_sh):
                return lw_cur, 0.0, 0.0
            wb_a = w_band[act_sh]
            wt_a = w_thr_vec[act_sh]
            lw_a = np.clip(np.log10(np.maximum(wb_a, 1e-30)), -12.0, 0.0)
            g_a = 10.0 ** np.interp(lw_a, lw_grid, lg_tab)
            g_a = np.where(np.log10(np.maximum(wb_a, 1e-30)) < -12.0, wb_a / (2.0 * (1.0 + p["tau_T"])), g_a)
            turn_a = np.sqrt(np.maximum(0.0, 1.0 - wt_a / wb_a))
            g_loc = mi_C_rate * g_a * turn_a * p["w_pe"]
            g_max = float(np.max(g_loc))
            dW_exp = w[act_sh] * (1.0 - np.exp(-2.0 * g_loc * dt_step))
            excess_frac = np.maximum(0.0, (wb_a - wt_a) / wb_a)
            dW_a = np.minimum(dW_exp, w[act_sh] * excess_frac)
            dW = float(np.sum(dW_a))
            if dW <= 0.0:
                return lw_cur, g_max, 0.0
            w_new = w.copy()
            w_new[act_sh] = np.maximum(w_new[act_sh] - dW_a, 1e-300)
            w_new = w_new + dW * tgt_prof
            return np.maximum(lw0, np.log(np.maximum(w_new, 1e-300))), g_max, dW
        elif mi_mode == "var_3d_VR12":
            w_src = w * src_mask
            Wc = float(np.sum(w_src))
            if Wc <= 0.0:
                return lw_cur, 0.0, 0.0
            kpar_bar = float(np.sum(kp_f * w_src) / Wc)
            sig_par2 = float(np.sum(((kp_f - kpar_bar) ** 2) * w_src) / Wc)
            sig_perp2 = float(np.sum((kt_f * kt_f) * w_src) / Wc)
            sig_eff_lamD = float(np.sqrt(sig_par2 + sig_perp2) * p["ue_over_c"])
            g_n, _, wt_nT = wb.fast_mi_rate(
                Wc / p["nT_over_Ub"], sig_eff_lamD, thr_mode=mi_thr_mode,
                C_thr=12.0, mu=p["mu"], tau_T=p["tau_T"],
            )
            g_mi = mi_C_rate * g_n * p["w_pe"]
            if g_mi <= 0.0:
                return lw_cur, 0.0, 0.0
            dW = min(Wc * (1.0 - np.exp(-2.0 * g_mi * dt_step)), max(0.0, Wc - wt_nT * p["nT_over_Ub"]))
            if dW <= 0.0:
                return lw_cur, g_mi, 0.0
            w_new = w * (1.0 - (dW / Wc) * src_mask) + dW * tgt_prof
            return np.maximum(lw0, np.log(np.maximum(w_new, 1e-300))), g_mi, dW
        elif mi_mode == "baikov_3d_res":
            rmask = is_res_f & src_mask
            w_src = w * rmask
            Wr = float(np.sum(w_src))
            if Wr <= 0.0:
                return lw_cur, 0.0, 0.0
            W_nT = Wr / p["nT_over_Ub"]
            W_thr_nT = 4.0 * (wc * wc + delta_baikov * delta_baikov) / (delta_baikov * p["w_pe"])
            if W_nT <= W_thr_nT:
                return lw_cur, 0.0, 0.0
            rad = max(0.0, 0.25 * W_nT * p["w_pe"] / delta_baikov - 1.0)
            g_mi = mi_C_rate * max(0.0, delta_baikov * np.sqrt(rad) - abs(wc))
            if g_mi <= 0.0:
                return lw_cur, 0.0, 0.0
            dW = min(Wr * (1.0 - np.exp(-2.0 * g_mi * dt_step)), max(0.0, Wr - W_thr_nT * p["nT_over_Ub"]))
            if dW <= 0.0:
                return lw_cur, g_mi, 0.0
            w_new = w * (1.0 - (dW / Wr) * rmask) + dW * tgt_prof
            return np.maximum(lw0, np.log(np.maximum(w_new, 1e-300))), g_mi, dW
        else:  # tot_3d
            w_src = w * src_mask
            Wc = float(np.sum(w_src))
            if Wc <= 0.0:
                return lw_cur, 0.0, 0.0
            keff_lamD = float(np.sqrt(np.sum((kmag_lamD * kmag_lamD) * w_src) / Wc))
            g_n, _, wt_nT = wb.fast_mi_rate(
                Wc / p["nT_over_Ub"], keff_lamD, thr_mode=mi_thr_mode,
                C_thr=mi_C_thr, mu=p["mu"], tau_T=p["tau_T"],
            )
            g_mi = mi_C_rate * g_n * p["w_pe"]
            if g_mi <= 0.0:
                return lw_cur, 0.0, 0.0
            dW = min(Wc * (1.0 - np.exp(-2.0 * g_mi * dt_step)), max(0.0, Wc - wt_nT * p["nT_over_Ub"]))
            if dW <= 0.0:
                return lw_cur, g_mi, 0.0
            w_new = w * (1.0 - (dW / Wc) * src_mask) + dW * tgt_prof
            return np.maximum(lw0, np.log(np.maximum(w_new, 1e-300))), g_mi, dW

    lw = lw0.copy()
    t = 0.0
    dt = min(1e5, t_end * 1e-4)
    steps = 0
    late_t0 = 0.4 * t_end
    P_late = W_late = Wc_late = Wr_late = dt_late = mi_on = 0.0
    E_inj = E_ll = E_coll = 0.0
    W_max = 0.0
    m_cond = kmag < 0.99

    while t < t_end and steps < max_steps:
        dt = min(dt, t_end - t)
        lw_d1, ell1, eco1 = apply_damp(lw, 0.5 * dt)
        w1 = np.exp(np.minimum(lw_d1, 100.0))
        k1 = 2.0 * (wi + K @ w1)
        k1[(lw_d1 <= lw0) & (k1 < 0.0)] = 0.0
        lwp = np.maximum(lw0, lw_d1 + dt * k1)
        if np.max(np.abs(lwp - lw_d1)) > 2.5 and dt > 1.0:
            dt = max(1.0, dt * 0.4)
            continue
        w2 = np.exp(np.minimum(lwp, 100.0))
        k2 = 2.0 * (wi + K @ w2)
        k2[(lwp <= lw0) & (k2 < 0.0)] = 0.0
        lwn_pre = np.maximum(lw0, lw_d1 + 0.5 * dt * (k1 + k2))
        w_cur_tot = max(float(np.sum(w1)), 1e-300)
        act = (w1 > 1e-12 * w_cur_tot) | (w2 > 1e-12 * w_cur_tot)
        err = float(np.max(np.abs(lwn_pre[act] - lwp[act]))) if np.any(act) else float(np.max(np.abs(lwn_pre - lwp)))
        if err < tol or dt <= 1.0:
            lwn_mi, g1, dW_mi = apply_mi(lwn_pre, dt)
            lwn, ell2, eco2 = apply_damp(lwn_mi, 0.5 * dt)
            P_step = 2.0 * (float(np.sum(wi * w1)) + float(np.sum(wi * w2)))
            W_step = 0.5 * (float(np.sum(w1)) + float(np.sum(w2)))
            Wc_step = 0.5 * (float(np.sum(w1[m_cond])) + float(np.sum(w2[m_cond])))
            Wr_step = 0.5 * (float(np.sum(w1[is_res_f])) + float(np.sum(w2[is_res_f])))
            W_max = max(W_max, W_step)
            E_inj += P_step * dt
            E_ll += ell1 + ell2
            E_coll += eco1 + eco2
            if g1 > 0.0:
                mi_on += dt
            if t + dt > late_t0:
                ov = (t + dt) - max(t, late_t0)
                P_late += P_step * ov
                W_late += W_step * ov
                Wc_late += Wc_step * ov
                Wr_late += Wr_step * ov
                dt_late += ov
            t += dt
            lw = lwn
            steps += 1
            fac = min(2.0, 0.85 * (tol / max(err, 1e-12)) ** 0.5)
            dt_next = max(1.0, dt * fac)
            if g1 > 0.0 and dW_mi > 0.0:
                dt_next = min(dt_next, max(2.0 / max(p["w_i0"], 1e-30), 0.002 * t_end))
            dt = dt_next
        else:
            dt = max(1.0, dt * max(0.2, 0.85 * (tol / err) ** 0.5))

    w_fin = np.exp(lw)
    W_fin = float(np.sum(w_fin))
    P_avg = (P_late / dt_late) if dt_late > 0 else float(4.0 * np.sum(wi * w_fin))
    W_sat = (W_late / dt_late) if dt_late > 0 else W_fin
    W_cond_sat = (Wc_late / dt_late) if dt_late > 0 else float(np.sum(w_fin[m_cond]))
    W_res_sat = (Wr_late / dt_late) if dt_late > 0 else float(np.sum(w_fin[is_res_f]))
    tau_rel = 0.5 / P_avg if P_avg > 0 else np.inf
    bal = (0.5 * E_inj - (W_fin + E_ll + E_coll)) / max(0.5 * E_inj, 1e-30)

    # Radial |k|-binned spectrum (log-spaced from kmin to kmax)
    k_edges = np.geomspace(kmin, kmax * 1.05, 45)
    w_rad, _ = np.histogram(kmag, bins=k_edges, weights=w_fin)
    k_cen = np.sqrt(k_edges[:-1] * k_edges[1:])

    return dict(
        T_e_eV=T_e_eV, n_e=n_e, n_b=n_b, gamma_b=gamma_b,
        n_kpar=n_kpar, n_kperp=n_kperp, n_phi=n_phi,
        with_coll=with_coll, with_mi=with_mi, mi_mode=mi_mode, growth_model=growth_model, mi_C_thr=mi_C_thr,
        nld_cons_err=nld_cons_err,
        t_reached=t, steps=steps,
        W_sat=W_sat, W_max=W_max, W_cond_sat=W_cond_sat, W_res_sat=W_res_sat,
        W_sat_over_nT=float(W_sat / p["nT_over_Ub"]),
        tau_rel=tau_rel, tau_rel_over_tau_IC=tau_rel / p["tau_IC"],
        mi_on_frac=mi_on / max(t, 1.0),
        energy_bal_err=float(bal),
        f_kmag_lt_0p5=float(np.sum(w_fin[kmag < 0.5]) / W_fin),
        f_kmag_lt_0p1=float(np.sum(w_fin[kmag < 0.1]) / W_fin),
        f_kmag_lt_0p01=float(np.sum(w_fin[kmag < 0.01]) / W_fin),
        f_kpar_lt_0p1=float(np.sum(w_fin[kp_f < 0.1]) / W_fin),
        k_rms=float(np.sqrt(np.sum(kmag * kmag * w_fin) / W_fin)),
        k_cond_rms=float(np.sqrt(np.sum((kmag[m_cond] ** 2) * w_fin[m_cond]) / max(float(np.sum(w_fin[m_cond])), 1e-300))),
        kpar_rms=float(np.sqrt(np.sum(kp_f * kp_f * w_fin) / W_fin)),
        kperp_rms=float(np.sqrt(np.sum(kt_f * kt_f * w_fin) / W_fin)),
        kmag_centers=k_cen.tolist(),
        w_radial=w_rad.tolist(),
        elapsed_s=round(time.time() - t0, 2),
        t_build_s=round(t_build, 2),
    )


if __name__ == "__main__":
    r = run_wke_3d_axi(with_coll=True, with_mi=True, mi_mode="shell_3d", t_end=3e10)
    print("3D axi self-test:", {k: r[k] for k in ("W_sat", "W_res_sat", "tau_rel_over_tau_IC", "mi_on_frac", "nld_cons_err", "energy_bal_err", "elapsed_s")})
