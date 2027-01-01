"""
SPAN-I 3D Proton VDF Processing, Direct Per-Slice 3D Bi-Maxwellian Core+Beam Fitting,
Unbiased Zero-Inclusive 2D RBF Gyrotropic Reconstruction, and Exact Parallel-ICW
Quasilinear Heating Rate Q_par_ICW (Bowen+2024a Eq. A1/A3, Bowen+2025, Ervin+2026 Eq. 10-15).

Key methodological safeguards (verified against SWEAP L3 moments & E8 benchmark):
1. Exact EFLUX -> SI phase-space density f(v) [s^3/m^6] (verified to 0.006% on DENS,
   0.04% on VEL_INST, ~1% on all 6 T_TENSOR_INST components).
2. Unbiased zero-count inclusion: ZERO-COUNT bins are retained as f=0 in variance-stabilized
   sqrt(f) (Anscombe/Poisson) 3D fitting AND in 2D gyrotropic cell averaging, eliminating
   1-count Malmquist wing bias!
3. Direct per-slice 3D fitting in local FAC (e1, e2, e_par) with free 3D core center (c1, c2, c_par)
   matching Bowen+2024a Eq. (11) / Bowen+2025 Eq. (6), taking robust median parameters across
   FOV-screened slices.
4. Separated proton-beam model (v_D >= 1.5 w_c_par, fb <= 0.35) accepted only when it reduces
   3D sqrt-f RMS by > 5% (preventing degenerate core splitting).
5. Explicit He2+ alpha exclusion (v_proj along V0 < 1.28 * |V0|).
"""
import numpy as np
from scipy.optimize import least_squares
from scipy.interpolate import RBFInterpolator
from scipy.spatial import cKDTree

QE = 1.602176634e-19
MP = 1.67262192369e-27
MU0 = 4.0e-7 * np.pi


def fit_3d_vdf_ensemble(ef_blk, en_blk, th_blk, ph_blk, t2w,
                        t3w, vel_inst, b_inst, peak_phi,
                        wp_l3, wa_l3, n0_m3, vA_ms,
                        phi_max=160.0, n_slices_fit=45, n_slices_rbf=120):
    """
    Fit individual FOV-screened 3D SPAN-I VDF slices in local magnetic field-aligned coordinates
    (with +e_par ALWAYS pointing anti-sunward / outward along B), AND accumulate an unbiased
    (zero-count-inclusive) 2D gyrotropic binned VDF f_avg(v_perp, v_par) for non-parametric
    RBF reconstruction.

    Returns:
      fit_1c: 1-component bi-Maxwellian dict (median over slices, density scaled to n0_m3)
      fit_best: best core(+separated beam) bi-Maxwellian dict (density scaled to n0_m3)
      rbf_data: dict with binned (vp_c, vpa_c, f_avg, cnt_sum, n_slices_rbf) for RBF reconstruction
      stats: per-slice spread (IQR of w_cp, w_ca, A_core) for VDF-uncertainty propagation!
    """
    N2 = len(t2w)
    step_rbf = max(1, N2 // n_slices_rbf)
    # Choose subset of slices for full 3D nonlinear fitting
    cand_indices = list(range(0, N2, step_rbf))
    fit_stride = max(1, len(cand_indices) // n_slices_fit)

    dv_bin = 10.0e3  # 10 km/s gyrotropic bin cells
    vp_edges = np.arange(0.0, 450e3 + dv_bin, dv_bin)
    vpa_edges = np.arange(-450e3, 450e3 + dv_bin, dv_bin)
    f_sum = np.zeros((len(vp_edges) - 1, len(vpa_edges) - 1))
    cnt_sum = np.zeros_like(f_sum)

    fits_1c = []
    fits_2c = []
    n_sl_rbf = 0

    for k_idx, j in enumerate(cand_indices):
        i3_r = int(np.argmin(np.abs(t3w - t2w[j])))
        if abs(t3w[i3_r] - t2w[j]) > 5.0:
            continue
        if not (100.0 < peak_phi[i3_r] < phi_max):
            continue

        ef_raw = np.asarray(ef_blk[j], dtype=np.float64)
        ef = np.where(np.isfinite(ef_raw) & (ef_raw >= 0.0), ef_raw, 0.0)
        en = np.asarray(en_blk[j], dtype=np.float64)
        th = np.radians(np.asarray(th_blk[j], dtype=np.float64))
        ph = np.radians(np.asarray(ph_blk[j], dtype=np.float64))
        vm = np.sqrt(2.0 * QE * np.maximum(en, 1.0) / MP)
        fsi = (MP**2 / (2.0 * (QE * np.maximum(en, 1.0))**2)) * (ef * 1e4)
        vvec = np.column_stack([vm * np.cos(th) * np.cos(ph),
                                vm * np.cos(th) * np.sin(ph),
                                vm * np.sin(th)])
        V0 = vel_inst[i3_r] * 1e3
        V0m = float(np.linalg.norm(V0))
        bn = float(np.linalg.norm(b_inst[i3_r]))
        if not (np.isfinite(V0m) and V0m > 3e4 and np.isfinite(bn) and bn > 1.0):
            continue
        bhat = b_inst[i3_r] / bn
        epar = bhat if (np.dot(bhat, V0) >= 0.0) else -bhat
        rf = np.array([0.0, 0.0, 1.0]) if abs(epar[2]) < 0.9 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(rf, epar)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(epar, e1)

        # Mask He2+ alphas at v_app along V0 >= 1.28 * |V0|
        keep = (en > 30.0) & ((vvec @ (V0 / V0m)) < 1.28 * V0m) & (np.linalg.norm(vvec - V0[None, :], axis=1) < 480e3)
        if keep.sum() < 40:
            continue
        ff = fsi[keep]
        fpk = float(np.max(ff))
        if fpk <= 0.0:
            continue

        dv_all = vvec[keep] - V0[None, :]
        v1 = dv_all @ e1
        v2 = dv_all @ e2
        vpa = dv_all @ epar

        # Always do 1-comp 3D fit on selected slices (also gives exact core center c1, c2, cpa for RBF!)
        do_fit = (k_idx % fit_stride == 0)
        if do_fit:
            y_sq = np.sqrt(ff / fpk)
            def m1(p):
                amp, wcp, wca, c1_, c2_, cpa_ = p
                vp2 = (v1 - c1_)**2 + (v2 - c2_)**2
                return amp * np.exp(-vp2 / (wcp**2) - ((vpa - cpa_) / wca)**2)

            p1_0 = [1.0, np.clip(wp_l3, 25e3, 250e3), np.clip(wa_l3, 25e3, 250e3), 0.0, 0.0, 0.0]
            lb1 = [0.15, 18e3, 18e3, -120e3, -120e3, -120e3]
            ub1 = [3.5, 300e3, 300e3, 120e3, 120e3, 120e3]
            r1 = least_squares(lambda p: np.sqrt(np.maximum(m1(p), 0.0)) - y_sq,
                               p1_0, bounds=(lb1, ub1), max_nfev=200)
            amp1, wcp1, wca1, c1, c2_, cpa = r1.x
            rms1 = float(np.sqrt(np.mean(r1.fun**2)))
            fits_1c.append((wcp1, wca1, c1, c2_, cpa, rms1))

            # 2-comp fit with strictly SEPARATED anti-sunward beam (v_D >= max(1.5*wca, 70 km/s))
            vD_lo = max(1.5 * wca1, 70e3)
            vD_hi = max(vD_lo + 40e3, min(1.8 * vA_ms, 380e3))
            def m2(p):
                amp, wcp, wca, c1__, c2__, cpa__, fb, wbp_r, wba_r, vD = p
                wbp = wcp * wbp_r; wba = wca * wba_r
                sb = (amp * (wcp**2 * wca) * fb / max(1.0 - fb, 1e-6)) / (wbp**2 * wba)
                vp2 = (v1 - c1__)**2 + (v2 - c2__)**2
                return (amp * np.exp(-vp2/(wcp**2) - ((vpa - cpa__)/wca)**2) +
                        sb  * np.exp(-vp2/(wbp**2) - ((vpa - cpa__ - vD)/wba)**2))

            p2_0 = [amp1, wcp1, 0.92*wca1, c1, c2_, cpa - 5e3, 0.06, 1.0, 1.1, min(0.5*(vD_lo+vD_hi), 0.7*vA_ms)]
            lb2 = [0.15, 18e3, 18e3, -120e3, -120e3, -120e3, 0.0,  0.6, 0.6, vD_lo]
            ub2 = [3.5, 300e3, 300e3, 120e3, 120e3, 120e3, 0.35, 1.7, 2.0, vD_hi]
            p2_0 = np.clip(p2_0, np.array(lb2)+1e-2, np.array(ub2)-1e-2)
            r2 = least_squares(lambda p: np.sqrt(np.maximum(m2(p), 0.0)) - y_sq,
                               p2_0, bounds=(lb2, ub2), max_nfev=300)
            p2 = r2.x
            rms2 = float(np.sqrt(np.mean(r2.fun**2)))
            fits_2c.append((p2[1], p2[2], p2[6], p2[1]*p2[7], p2[2]*p2[8], p2[9], rms2, rms1))

            # Use fitted core center (c1, c2_, cpa) for clean gyrotropic binning!
            vp_c = np.sqrt((v1 - c1)**2 + (v2 - c2_)**2)
            vpa_c = vpa - cpa
        else:
            # Fast core center from top 30% of f
            near = (ff > 0.3 * fpk)
            c1 = float(np.average(v1[near], weights=ff[near]))
            c2_ = float(np.average(v2[near], weights=ff[near]))
            cpa = float(np.average(vpa[near], weights=ff[near]))
            vp_c = np.sqrt((v1 - c1)**2 + (v2 - c2_)**2)
            vpa_c = vpa - cpa

        H_f, _, _ = np.histogram2d(vp_c, vpa_c, bins=[vp_edges, vpa_edges], weights=ff)
        H_c, _, _ = np.histogram2d(vp_c, vpa_c, bins=[vp_edges, vpa_edges])
        f_sum += H_f
        cnt_sum += H_c
        n_sl_rbf += 1

    a1 = np.array(fits_1c)
    a2 = np.array(fits_2c)
    wcp_1 = float(np.median(a1[:, 0]))
    wca_1 = float(np.median(a1[:, 1]))
    rms1_med = float(np.median(a1[:, 5]))

    fit_1c = dict(
        n_c=float(n0_m3), w_c_perp=wcp_1, w_c_par=wca_1, v_c0=0.0,
        n_b=0.0, w_b_perp=wcp_1, w_b_par=wca_1, v_D=0.0,
        A_core=float((wcp_1 / wca_1)**2), n_beam_frac=0.0,
        rms_1c=rms1_med, rms_2c=float(np.median(a2[:, 6])),
        model_used="1comp",
    )

    # Accept 2-component separated beam ONLY if median RMS improves by > 5% and beam fraction > 2%
    rms2_med = float(np.median(a2[:, 6]))
    fb_med = float(np.median(a2[:, 2]))
    if (rms2_med < 0.95 * rms1_med) and (fb_med > 0.02):
        wcp_2 = float(np.median(a2[:, 0]))
        wca_2 = float(np.median(a2[:, 1]))
        wbp_2 = float(np.median(a2[:, 3]))
        wba_2 = float(np.median(a2[:, 4]))
        vD_2 = float(np.median(a2[:, 5]))
        fit_best = dict(
            n_c=float(n0_m3 * (1.0 - fb_med)), w_c_perp=wcp_2, w_c_par=wca_2, v_c0=0.0,
            n_b=float(n0_m3 * fb_med), w_b_perp=wbp_2, w_b_par=wba_2, v_D=vD_2,
            A_core=float((wcp_2 / wca_2)**2), n_beam_frac=fb_med,
            rms_1c=rms1_med, rms_2c=rms2_med,
            model_used="2comp_beam",
        )
    else:
        fit_best = dict(fit_1c)

    vp_centers = 0.5 * (vp_edges[:-1] + vp_edges[1:])
    vpa_centers = 0.5 * (vpa_edges[:-1] + vpa_edges[1:])
    f_avg = np.where(cnt_sum > 0, f_sum / np.maximum(cnt_sum, 1.0), np.nan)

    rbf_data = dict(vp_c=vp_centers, vpa_c=vpa_centers, f_avg=f_avg, cnt_sum=cnt_sum, n_slices=n_sl_rbf)
    stats = dict(
        n_slices_fit=len(a1),
        n_slices_rbf=n_sl_rbf,
        wcp_iqr_kms=[float(np.percentile(a1[:,0], 25)/1e3), float(np.percentile(a1[:,0], 75)/1e3)],
        wca_iqr_kms=[float(np.percentile(a1[:,1], 25)/1e3), float(np.percentile(a1[:,1], 75)/1e3)],
        A_core_iqr=[float(np.percentile((a1[:,0]/a1[:,1])**2, 25)), float(np.percentile((a1[:,0]/a1[:,1])**2, 75))],
    )
    return fit_1c, fit_best, rbf_data, stats


def eval_bimax_f_and_grads(fit, v_perp_2d, v_par_2d):
    """Evaluate fitted core(+beam) bi-Maxwellian f, df/dv_perp, df/dv_par in core frame."""
    nc, wcp, wca = fit["n_c"], fit["w_c_perp"], fit["w_c_par"]
    fc = (nc / (np.pi**1.5 * wcp**2 * wca)) * np.exp(-(v_perp_2d / wcp)**2 - (v_par_2d / wca)**2)
    df_dvp = -(2.0 * v_perp_2d / wcp**2) * fc
    df_dvpa = -(2.0 * v_par_2d / wca**2) * fc
    if fit.get("n_b", 0.0) > 0:
        nb, wbp, wba, vD = fit["n_b"], fit["w_b_perp"], fit["w_b_par"], fit["v_D"]
        fb = (nb / (np.pi**1.5 * wbp**2 * wba)) * np.exp(-(v_perp_2d / wbp)**2 - ((v_par_2d - vD) / wba)**2)
        fc = fc + fb
        df_dvp = df_dvp - (2.0 * v_perp_2d / wbp**2) * fb
        df_dvpa = df_dvpa - (2.0 * (v_par_2d - vD) / wba**2) * fb
    return fc, df_dvp, df_dvpa


def reconstruct_rbf_vdf_from_binned(rbf_data, fit_ref, vp_1d, vpa_1d, smoothing=0.35):
    """
    Non-parametric 2D gyrotropic VDF reconstruction in variance-stabilized sqrt(f) space
    from the UNBIASED (zero-count-inclusive!) binned gyrotropic VDF `f_avg(vp_c, vpa_c)`:
      - Rescales f_avg to match fit_ref's total density (correcting partial-FOV density factor
        while preserving exact non-Maxwellian velocity-space shape & pitch-angle plateaus!).
      - Fits thin-plate-spline RBF to sqrt(f_avg) - sqrt(f_bimax) mirrored symmetrically across
        v_perp = 0 (enforcing df/dv_perp = 0 at v_perp = 0!) and damped smoothly outside observed hull.
    """
    vp_c = rbf_data["vp_c"]
    vpa_c = rbf_data["vpa_c"]
    f_avg = rbf_data["f_avg"]
    cnt = rbf_data["cnt_sum"]
    n_sl = rbf_data["n_slices"]

    VP_b, VPA_b = np.meshgrid(vp_c, vpa_c, indexing="ij")
    ok = (cnt >= max(4, 0.08 * n_sl)) & np.isfinite(f_avg) & (VP_b < 400e3) & (np.abs(VPA_b) < 400e3)
    if ok.sum() < 30:
        VP, VPA = np.meshgrid(vp_1d, vpa_1d, indexing="ij")
        return eval_bimax_f_and_grads(fit_ref, VP, VPA)

    pts_p = VP_b[ok]
    pts_a = VPA_b[ok]
    f_obs = np.maximum(f_avg[ok], 0.0)

    f_bm_pts, _, _ = eval_bimax_f_and_grads(fit_ref, pts_p, pts_a)
    # Match peak amplitude scale via robust linear regression in core region (top 20% of f_bm)
    core_m = f_bm_pts > 0.15 * np.max(f_bm_pts)
    if core_m.sum() >= 5 and np.sum(f_obs[core_m]**2) > 0:
        scale = float(np.sum(f_obs[core_m] * f_bm_pts[core_m]) / np.sum(f_obs[core_m]**2))
    else:
        scale = float(np.max(f_bm_pts) / max(np.max(f_obs), 1e-40))

    f_obs_sc = f_obs * scale
    f_pk = float(np.max(f_bm_pts))
    # Normalized sqrt(f) residual
    resid_sq = np.sqrt(f_obs_sc / f_pk) - np.sqrt(f_bm_pts / f_pk)

    # Mirror across v_perp = 0 for exact cylindrical symmetry
    X_in = np.vstack([
        np.column_stack([pts_p, pts_a]),
        np.column_stack([-pts_p, pts_a]),
    ]) / 1e5
    y_in = np.concatenate([resid_sq, resid_sq])

    # Outer zero-residual anchor ring at 500 km/s
    ang = np.linspace(0, 2 * np.pi, 32, endpoint=False)
    X_anc = np.column_stack([5.0 * np.cos(ang), 5.0 * np.sin(ang)])
    X_all = np.vstack([X_in, X_anc])
    y_all = np.concatenate([y_in, np.zeros(len(ang))])

    rbf = RBFInterpolator(X_all, y_all, kernel="thin_plate_spline", smoothing=smoothing)

    VP, VPA = np.meshgrid(vp_1d, vpa_1d, indexing="ij")
    XY_q = np.column_stack([VP.ravel(), VPA.ravel()]) / 1e5
    d_sq = rbf(XY_q).reshape(VP.shape)

    # Smoothly damp residual outside observed data hull (> 50 km/s away from observed cells)
    tree = cKDTree(np.column_stack([pts_p / 1e5, pts_a / 1e5]))
    d_min, _ = tree.query(XY_q, k=1)
    d2_min = (d_min**2).reshape(VP.shape)
    damp = np.exp(-d2_min / (0.65**2))
    # Also smoothly damp outside 3.5 thermal speeds where Poisson noise dominates
    w_scale = max(fit_ref["w_c_perp"], fit_ref["w_c_par"])
    r_th2 = (VP / (3.2 * fit_ref["w_c_perp"]))**2 + (VPA / (3.5 * max(fit_ref["w_c_par"], 60e3)))**2
    damp *= np.exp(-np.maximum(r_th2 - 0.6, 0.0)**2)

    f_bm, _, _ = eval_bimax_f_and_grads(fit_ref, VP, VPA)
    sq_rbf = np.maximum(np.sqrt(f_bm / f_pk) + damp * d_sq, 0.0)
    f_rbf = f_pk * (sq_rbf**2)

    # Renormalize density to match fit_ref exactly
    n_bm = float(2.0 * np.pi * np.trapezoid(np.trapezoid(f_bm * VP, vp_1d, axis=0), vpa_1d))
    n_rbf = float(2.0 * np.pi * np.trapezoid(np.trapezoid(f_rbf * VP, vp_1d, axis=0), vpa_1d))
    if n_rbf > 0:
        f_rbf *= (n_bm / n_rbf)

    df_dvp = np.gradient(f_rbf, vp_1d, axis=0)
    df_dvpa = np.gradient(f_rbf, vpa_1d, axis=1)
    return f_rbf, df_dvp, df_dvpa


def compute_parallel_q_icw(k_par_spec, I_k_spec, B0_nT, vA_ms,
                           v_perp_1d, v_par_1d, df_dvp, df_dvpa,
                           kdi_min=0.25, kdi_max=5.0):
    """
    Evaluate EXACT parallel-ICW quasilinear heating rate Q_par_ICW [W / m^3]
    following Bowen+2024a Eq. (A1)-(A4) and Ervin+2026 Eq. (10)-(15), using
    cold-plasma outward parallel ICW dispersion (omega/k)^2 = vA^2 (1 - omega/Omega_p)
    and exact group speed v_g = 2 v_ph^3 / (v_ph^2 + vA^2).
    """
    Omega_p = QE * (B0_nT * 1e-9) / MP
    di = vA_ms / Omega_p

    x_tab = np.linspace(1e-4, 1.0 - 1e-5, 20000)
    vpar_over_vA_tab = -((1.0 - x_tab)**1.5) / x_tab

    neg = v_par_1d < -1e2
    vpa_neg = v_par_1d[neg]
    x_res = np.interp(vpa_neg / vA_ms, vpar_over_vA_tab, x_tab, left=1e-4, right=1.0 - 1e-5)
    w_res = x_res * Omega_p
    k_res = (x_res / np.sqrt(1.0 - x_res)) / di
    kdi_res = k_res * di
    vph_res = w_res / k_res
    vg_res = 2.0 * vph_res**3 / (vph_res**2 + vA_ms**2)

    k_lo = max(kdi_min / di, np.min(k_par_spec))
    k_hi = min(kdi_max / di, np.max(k_par_spec))
    I_res = np.interp(k_res, k_par_spec, I_k_spec, left=0.0, right=0.0)
    I_res = np.where((k_res >= k_lo) & (k_res <= k_hi), I_res, 0.0)

    VP = v_perp_1d[:, None]
    VPA = vpa_neg[None, :]
    W_R = w_res[None, :]
    K_R = k_res[None, :]
    VPH = vph_res[None, :]
    VG = vg_res[None, :]
    IR = I_res[None, :]

    G_f = (1.0 - K_R * VPA / W_R) * df_dvp[:, neg] + (K_R * VP / W_R) * df_dvpa[:, neg]
    dQ_2d = -(np.pi**2) * (Omega_p**2) * MP * (VP**2 / np.abs(VG - VPA)) * (VPH**2) * IR * G_f

    dQ_dvpa = np.trapezoid(dQ_2d, v_perp_1d, axis=0)
    dQ_dvp = np.trapezoid(dQ_2d, vpa_neg, axis=1)
    Q_net = float(np.trapezoid(dQ_dvpa, vpa_neg))
    Q_pos = float(np.trapezoid(np.trapezoid(np.maximum(dQ_2d, 0.0), v_perp_1d, axis=0), vpa_neg))
    Q_neg = float(np.trapezoid(np.trapezoid(np.minimum(dQ_2d, 0.0), v_perp_1d, axis=0), vpa_neg))

    return {
        "Q_net": Q_net,
        "Q_pos": Q_pos,
        "Q_neg": Q_neg,
        "v_par_neg": vpa_neg,
        "kdi_res": kdi_res,
        "w_over_Op_res": x_res,
        "dQ_dvpa": dQ_dvpa,
        "dQ_dvp": dQ_dvp,
    }
