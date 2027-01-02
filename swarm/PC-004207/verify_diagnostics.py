#!/usr/bin/env python3
"""
Fast Offline Diagnostic & Sensitivity Verification Suite for PC-004207 (~2.5 min on 1 CPU core).

Verifies four targeted numerical and physical diagnostics directly from data_cache/:
  D1. Full 108-point round-trip verification of f_slab_crit_for_target, monotonicity,
      and direct-VFP check on Wind GLE 71 (wind_20120517).
  D2. Pitch-angle resonance-dip (mu = +- v_A/v) discretization sensitivity via exact
      harmonic face homogenization on all 5 PSP intervals (100 keV, 10 MeV, 100 MeV)
      plus invariance check on smooth isotropic curvature runs.
  D3. Sharp-step curvature de-biasing & log- vs. linear scale-interpolation sensitivity
      on wind_20220402 and wind_20110809.
  D4. First-principles 3D synthetic-field tail-probability recovery check under C_med
      rescaling on the identical N=128 virtual-spacecraft benchmark field.

Usage (offline from cached NASA CDAWeb summaries):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_diagnostics.py
"""

import os
import sys
import json
import time
import numpy as np
from scipy.optimize import brentq
from scipy.ndimage import gaussian_filter1d

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from qlt_3d import (
    AU_CM, proton_kinematics, D_mumu_slab_exact, D_mumu_gs95_exact,
    stretched_mu_grid_pos, gs95_projected_1d_spectrum, slab_spectrum_3part,
)
from vfp_mirror_curv import solve_vfp_1d
from boris_validation import generate_gs95_3d_field, compute_exact_3d_curvature_stats
from run_all import mirror_concat_profile, resample_profile, solve_coupled_vfp_or_asymp


def harmonic_face_D(D_fn, n_mu, n_sub=40):
    """Exact 1D finite-volume harmonic face diffusivity between adjacent mu cell centers."""
    mu_faces = np.linspace(-1.0, 1.0, n_mu + 1)
    mu_c = 0.5 * (mu_faces[:-1] + mu_faces[1:])
    D_harm = np.zeros(n_mu + 1)
    for j in range(1, n_mu):
        a, b = mu_c[j - 1], mu_c[j]
        if a < 0.0 < b:
            t = np.linspace(0.0, 1.0, n_sub + 1) ** 3
            u = np.concatenate([-t[::-1] * (-a), t[1:] * b])
        else:
            u = np.linspace(a, b, n_sub + 1)
        um = 0.5 * (u[:-1] + u[1:])
        du = np.diff(u)
        vals = np.maximum(D_fn(um), 1e-30)
        D_harm[j] = (b - a) / np.sum(du / vals)
    return D_harm


def interp_curv_P_mode(curv_table, r_g_cm, C_key="1.6", key="P_gt_1", mode="log"):
    ls = np.array([row["l_cm"] for row in curv_table], dtype=float)
    Ps = np.array([row["all_khat_l"]["debias_C"][C_key][key] for row in curv_table], dtype=float)
    lc = float(np.clip(r_g_cm, ls[0], ls[-1]))
    if mode == "log":
        return float(np.exp(np.interp(np.log(lc), np.log(ls), np.log(np.maximum(Ps, 1e-30)))))
    return float(np.interp(np.log(lc), np.log(ls), Ps))


def run_D1_roundtrip_and_wind(summ, profs, res):
    max_rel = 0.0
    worst = None
    special = []
    inv_b05 = 0
    for name, rec in res["transport_matrix"].items():
        dp = summ[name]
        sp, Bp = profs[f"{name}_s"], profs[f"{name}_B"]
        k_min = 1.0 / dp["acf"]["L_c_e_cm"]
        k_d = 0.3 / (dp["d_i_km"] * 1e5)
        for e in rec["energies"]:
            if e["lam_mir_curv_b05_AU"] > e["lam_mir_curv_deb_AU"] * (1.0 + 1e-6):
                inv_b05 += 1
            E_keV = e["E_keV"]
            fcrit = e["f_slab_crit_for_target"]
            targ = e["lam_target_AU"]
            meth = e["f_slab_crit_method"]
            kin = proton_kinematics(E_keV, dp["B0_mean_nT"])
            dB2_fit = float(dp["aniso_fit"]["dB2_fit_nT2"])
            def D_fn(mf, f_s=fcrit, E=E_keV, d=dp, km=k_min, kd=k_d, amp=dB2_fit):
                return f_s * D_mumu_slab_exact(
                    mf, E, d["B0_mean_nT"], amp, km, s=5.0/3.0,
                    k_d_cgs=kd, p=2.8, v_A_cgs=d["v_A_kms"] * 1e5, sigma_c=d["sigma_c"]
                )
            r = solve_coupled_vfp_or_asymp(sp, Bp, D_fn, kin["v"])
            lam_out = r["lambda_cm"] / AU_CM
            rel = abs(lam_out - targ) / targ
            if meth in ("bounce_averaged_asymp_vfp_ceiling", "vfp_1d_centered_upper_cap"):
                special.append({"interval": name, "E_keV": E_keV, "method": meth,
                                "f_crit": fcrit, "lam_eval_AU": lam_out, "target_AU": targ})
            elif rel > max_rel:
                max_rel = rel
                worst = {"interval": name, "E_keV": E_keV, "method": meth,
                         "f_crit": fcrit, "lam_eval_AU": lam_out, "target_AU": targ, "rel_err": rel}

    # Direct VFP at f_slab=1 on wind_20120517 (GLE 71), plus single-bin perp_70_90 inertial-range amplitude check
    dp = summ["wind_20120517"]
    sp, Bp = profs["wind_20120517_s"], profs["wind_20120517_B"]
    k_min = 1.0 / dp["acf"]["L_c_e_cm"]
    k_d = 0.3 / (dp["d_i_km"] * 1e5)
    dB2_fit_gle = float(dp["aniso_fit"]["dB2_fit_nT2"])
    sl, Bl = mirror_concat_profile(sp, Bp, 6)
    se, Be = resample_profile(sl, Bl, 1024)
    gle71_direct = []
    for E_keV in [100.0, 10000.0, 100000.0]:
        kin = proton_kinematics(E_keV, dp["B0_mean_nT"])
        def D_unit(mf, E=E_keV):
            return D_mumu_slab_exact(
                mf, E, dp["B0_mean_nT"], dB2_fit_gle, k_min, s=5.0/3.0,
                k_d_cgs=k_d, p=2.8, v_A_cgs=dp["v_A_kms"] * 1e5, sigma_c=dp["sigma_c"]
            )
        mf96 = np.linspace(-1.0, 1.0, 97)
        D_pt = D_unit(mf96); D_pt[0] = 0.0; D_pt[-1] = 0.0
        D_hm = harmonic_face_D(D_unit, 96)
        l_pt = solve_vfp_1d(se, Be, D_pt, kin["v"], n_mu=96, mu_scheme="centered")["lambda_interior"] / AU_CM
        l_hm = solve_vfp_1d(se, Be, D_hm, kin["v"], n_mu=96, mu_scheme="centered")["lambda_interior"] / AU_CM
        gle71_direct.append({"E_keV": E_keV, "lam_f1_pt96_AU": float(l_pt), "lam_f1_harm96_AU": float(l_hm)})

    # Single-bin perp_70_90 inertial-range amplitude check on wind_20120517
    af_g = dp["aniso_fit"]
    k_bg = np.array(dp["spectra"]["k_bin_cgs"], dtype=float)
    ir_g = (k_bg >= af_g["k_lo_ir_cgs"]) & (k_bg <= af_g["k_hi_ir_cgs"])
    p_perp_g = np.array(dp["spectra"]["stratified"]["perp_70_90"]["P_tot_k"], dtype=float)[ir_g]
    k_ir_g = k_bg[ir_g]
    ok_g = np.isfinite(p_perp_g) & (p_perp_g > 0)
    th_rg = np.deg2rad(80.0)
    Lc_g = dp["acf"]["L_c_e_cm"]
    P_gs_g = gs95_projected_1d_spectrum(k_ir_g[ok_g], th_rg, 1.0, Lc_g, envelope="step", n_quad=160)
    P_sl_g = slab_spectrum_3part(k_ir_g[ok_g] / np.cos(th_rg), 1.0, 1.0 / Lc_g, s=5.0/3.0) / np.cos(th_rg)
    gle71_ir_amp = {}
    for fs_g in [0.0, 0.18, 0.32]:
        A_g = float(np.exp(np.mean(np.log(p_perp_g[ok_g] / ((1.0 - fs_g) * P_gs_g + fs_g * P_sl_g)))))
        gle71_ir_amp[f"f_{fs_g:.2f}"] = {"A_fit_nT2": A_g, "A_fit_over_dB_tot2": A_g / dp["dB_tot2_nT2"]}

    # Profile-amplitude shift A(f_u95) / dB2_fit across all 8 multi-angle intervals
    bin_angles = {"par_0_20": 12.0, "obl_20_45": 33.0, "obl_45_70": 58.0, "perp_70_90": 80.0}
    amp_profile_check = {}
    for name_i, d_i in summ.items():
        af_i = d_i["aniso_fit"]
        if not np.isfinite(af_i["f_slab_u95"]):
            continue
        k_bi = np.array(d_i["spectra"]["k_bin_cgs"], dtype=float)
        P_ai = np.array(d_i["spectra"]["P_all_k"], dtype=float)
        ir_i = np.isfinite(P_ai) & (P_ai > 0) & (k_bi >= af_i["k_lo_ir_cgs"]) & (k_bi <= af_i["k_hi_ir_cgs"])
        k_iri = k_bi[ir_i]
        Lc_i = d_i["acf"]["L_c_e_cm"]
        obs_y, gs_b, sl_b = [], [], []
        for bn, th_d in bin_angles.items():
            st_i = d_i["spectra"]["stratified"][bn]
            if st_i["count"] >= 3 and st_i["P_tot_k"] is not None:
                arr_i = np.array(st_i["P_tot_k"], dtype=float)[ir_i]
                ok_i = np.isfinite(arr_i) & (arr_i > 0)
                if np.sum(ok_i) >= 4:
                    th_ri = np.deg2rad(th_d)
                    obs_y.append(arr_i[ok_i])
                    gs_b.append(gs95_projected_1d_spectrum(k_iri[ok_i], th_ri, 1.0, Lc_i, envelope="step", n_quad=160))
                    sl_b.append(slab_spectrum_3part(k_iri[ok_i] / np.cos(th_ri), 1.0, 1.0 / Lc_i, s=5.0/3.0) / np.cos(th_ri))
        y_a, g_a, s_a = np.concatenate(obs_y), np.concatenate(gs_b), np.concatenate(sl_b)
        A_b = float(af_i["dB2_fit_nT2"])
        fu_i = float(af_i["f_slab_u95"])
        A_u = float(np.exp(np.mean(np.log(y_a / np.maximum((1.0 - fu_i) * g_a + fu_i * s_a, 1e-30)))))
        amp_profile_check[name_i] = {
            "dB_tot2_nT2": float(d_i["dB_tot2_nT2"]),
            "dB2_fit_nT2": A_b,
            "dB2_fit_over_dB_tot2": float(A_b / d_i["dB_tot2_nT2"]),
            "A_at_fu95_nT2": A_u,
            "A_at_fu95_over_dB2_fit": float(A_u / A_b),
        }

    return {
        "n_normal_roots": 108 - len(special),
        "max_roundtrip_rel_err": float(max_rel),
        "worst_root": worst,
        "special_roots": special,
        "n_b05_b1_inversions": inv_b05,
        "gle71_direct_vfp_f1": gle71_direct,
        "gle71_single_bin_ir_amp": gle71_ir_amp,
        "amp_profile_check": amp_profile_check,
    }


def run_D2_harmonic_psp(summ, profs, res):
    psp_rows = []
    for name in ["psp_E08_008au", "psp_E10_010au", "psp_E05_013au", "psp_E10_025au", "psp_E05_045au"]:
        dp = summ[name]
        rec = res["transport_matrix"][name]
        sp, Bp = profs[f"{name}_s"], profs[f"{name}_B"]
        k_min = 1.0 / dp["acf"]["L_c_e_cm"]
        k_d = 0.3 / (dp["d_i_km"] * 1e5)
        sl, Bl = mirror_concat_profile(sp, Bp, 6)
        se1024, Be1024 = resample_profile(sl, Bl, 1024)
        se2048, Be2048 = resample_profile(sl, Bl, 2048)
        for E_keV in [100.0, 10000.0, 100000.0]:
            e = [x for x in rec["energies"] if abs(x["E_keV"] - E_keV) < 1e-3][0]
            f_pt = e["f_slab_crit_for_target"]
            targ = e["lam_target_AU"]
            meth = e["f_slab_crit_method"]
            if meth == "bounce_averaged_asymp":
                psp_rows.append({
                    "interval": name, "E_keV": E_keV, "method": meth,
                    "f_pt": float(f_pt), "f_harm_1024_96": float(f_pt),
                    "nmu_shift_96_to_192_pct": 0.0, "ns_shift_1024_to_2048_pct": 0.0,
                })
                continue
            kin = proton_kinematics(E_keV, dp["B0_mean_nT"])
            dB2_fit_p = float(dp["aniso_fit"]["dB2_fit_nT2"])
            def D_unit(mf, E=E_keV, amp=dB2_fit_p):
                return D_mumu_slab_exact(
                    mf, E, dp["B0_mean_nT"], amp, k_min, s=5.0/3.0,
                    k_d_cgs=k_d, p=2.8, v_A_cgs=dp["v_A_kms"] * 1e5, sigma_c=dp["sigma_c"]
                )
            Dh96 = harmonic_face_D(D_unit, 96)
            Dh192 = harmonic_face_D(D_unit, 192)
            def eval_h(a, se, Be, Dh, nmu):
                return solve_vfp_1d(se, Be, a * Dh, kin["v"], n_mu=nmu, mu_scheme="centered")["lambda_interior"] / AU_CM
            f_h = float(np.exp(brentq(
                lambda la: np.log(eval_h(np.exp(la), se1024, Be1024, Dh96, 96) / targ),
                np.log(f_pt * 0.2), np.log(f_pt * 2.5), rtol=1e-3
            )))
            lam_h192 = eval_h(f_h, se1024, Be1024, Dh192, 192)
            lam_h2048 = eval_h(f_h, se2048, Be2048, Dh96, 96)
            psp_rows.append({
                "interval": name, "E_keV": E_keV, "method": meth,
                "f_pt": float(f_pt), "f_harm_1024_96": f_h,
                "f_harm_over_f_pt": float(f_h / f_pt),
                "nmu_shift_96_to_192_pct": float((lam_h192 / targ - 1.0) * 100.0),
                "ns_shift_1024_to_2048_pct": float((lam_h2048 / targ - 1.0) * 100.0),
            })

    # Smooth isotropic curvature invariance check
    iso_checks = []
    for name in ["wind_20220402", "wind_20110809", "psp_E08_008au", "psp_E05_013au"]:
        dp = summ[name]
        e = [x for x in res["transport_matrix"][name]["energies"] if abs(x["E_keV"] - 10000.0) < 1e-3][0]
        sp, Bp = profs[f"{name}_s"], profs[f"{name}_B"]
        kin = proton_kinematics(10000.0, dp["B0_mean_nT"])
        nu = kin["v"] * e["P_curv_deb_b1"] / kin["r_g"]
        D_fn = lambda m, nu_v=nu: 0.5 * nu_v * (1.0 - m**2)
        sl, Bl = mirror_concat_profile(sp, Bp, 6)
        se, Be = resample_profile(sl, Bl, 1024)
        mf96 = np.linspace(-1.0, 1.0, 97)
        D_pt = D_fn(mf96); D_pt[0] = 0.0; D_pt[-1] = 0.0
        D_hm = harmonic_face_D(D_fn, 96, n_sub=20)
        l_pt = solve_vfp_1d(se, Be, D_pt, kin["v"], n_mu=96, mu_scheme="centered")["lambda_interior"] / AU_CM
        l_hm = solve_vfp_1d(se, Be, D_hm, kin["v"], n_mu=96, mu_scheme="centered")["lambda_interior"] / AU_CM
        iso_checks.append({"interval": name, "E_keV": 10000.0, "diff_pct": float((l_hm / l_pt - 1.0) * 100.0)})

    return {"psp_slab_harmonic": psp_rows, "isotropic_curv_invariance": iso_checks}


def run_D3_step_sensitivity(summ, profs, res):
    out = {}
    mu_pos = stretched_mu_grid_pos(n_pts=60, mu_min=0.01, power=2.0)
    mu_full = np.concatenate([-mu_pos[::-1], mu_pos])
    for name in ["wind_20220402", "wind_20110809"]:
        dp = summ[name]
        sp, Bp = profs[f"{name}_s"], profs[f"{name}_B"]
        dB_t = dp["dB_tot2_nT2"]
        cb = dp["compressibility_CB"]
        rows = []
        for E_keV in [100.0, 300.0, 1000.0, 10000.0, 100000.0]:
            kin = proton_kinematics(E_keV, dp["B0_mean_nT"])
            Ds, Dp = D_mumu_gs95_exact(
                mu_full, E_keV, dp["B0_mean_nT"], (1.0 - cb) * dB_t, dp["acf"]["L_c_e_cm"],
                dp["v_A_kms"] * 1e5, dB_pseudo2_nT2=cb * dB_t, sigma_c=dp["sigma_c"],
                mode="resonant", envelope="step", n_max=20, n_kperp=400
            )
            D_gs = Ds + Dp
            entry = {"E_keV": E_keV, "r_g_km": float(kin["r_g"] / 1e5), "by_C": {}}
            for ck in ["1.0", "1.4", "1.6", "1.8"]:
                c_res = {}
                for label, pkey, mode in [("b1_log", "P_birm_b1", "log"),
                                          ("step_log", "P_gt_1", "log"),
                                          ("step_lin", "P_gt_1", "lin")]:
                    P_val = interp_curv_P_mode(dp["curvature_table"], kin["r_g"], C_key=ck, key=pkey, mode=mode)
                    nu = kin["v"] * P_val / kin["r_g"]
                    def D_tot(m, dg=D_gs, nv=nu):
                        return np.interp(m, mu_full, dg, left=0.0, right=0.0) + 0.5 * nv * (1.0 - m**2)
                    lam = solve_coupled_vfp_or_asymp(sp, Bp, D_tot, kin["v"])["lambda_cm"] / AU_CM
                    c_res[label] = float(lam)
                entry["by_C"][ck] = c_res
            rows.append(entry)
        out[name] = rows
    return out


def run_D4_3d_tail_recovery():
    """Exact same N=128 field & track ensemble as validate_single_spacecraft_curvature_bias."""
    N, n_tracks, seed = 128, 120, 42
    B_grid, Lbox, L0, _ = generate_gs95_3d_field(
        N=N, dB_over_B0=0.5, pseudo_frac=0.25, intermittent_bends=0.25,
        bend_mode="additive", n_bends=48, bend_width_frac=0.022, seed=seed
    )
    dx = Lbox / N
    B_rms = float(np.sqrt(np.mean(np.sum(B_grid**2, axis=-1))))
    scales = [0.12, 0.25, 0.50]
    angles = [15.0, 45.0, 60.0, 90.0]
    s3d = compute_exact_3d_curvature_stats(B_grid, Lbox, L0, scales)

    rng = np.random.default_rng(seed + 100)
    ds = 0.5 * dx
    n_pts = int(round(2.5 * Lbox / ds))
    s_pts = np.arange(n_pts) * ds
    starts = rng.uniform(0.0, Lbox, size=(n_tracks, 3))
    phis = rng.uniform(0.0, 2.0 * np.pi, size=n_tracks)

    def sample_B(x, y, z):
        gx, gy, gz = (x / dx) % N, (y / dx) % N, (z / dx) % N
        ix, iy, iz = np.floor(gx).astype(int) % N, np.floor(gy).astype(int) % N, np.floor(gz).astype(int) % N
        ix1, iy1, iz1 = (ix + 1) % N, (iy + 1) % N, (iz + 1) % N
        fx, fy, fz = (gx - ix)[:, None], (gy - iy)[:, None], (gz - iz)[:, None]
        ox, oy, oz = 1.0 - fx, 1.0 - fy, 1.0 - fz
        return (
            ox*oy*oz*B_grid[ix, iy, iz] + ox*oy*fz*B_grid[ix, iy, iz1] +
            ox*fy*oz*B_grid[ix, iy1, iz] + ox*fy*fz*B_grid[ix, iy1, iz1] +
            fx*oy*oz*B_grid[ix1, iy, iz] + fx*oy*fz*B_grid[ix1, iy, iz1] +
            fx*fy*oz*B_grid[ix1, iy1, iz] + fx*fy*fz*B_grid[ix1, iy1, iz1]
        )

    out = []
    for th_deg in angles:
        th = np.deg2rad(th_deg)
        st, ct = np.sin(th), np.cos(th)
        kh_all = {lr: [] for lr in scales}
        for tr in range(n_tracks):
            Bt = sample_B(starts[tr, 0] + st*np.cos(phis[tr])*s_pts,
                          starts[tr, 1] + st*np.sin(phis[tr])*s_pts,
                          starts[tr, 2] + ct*s_pts)
            for lr in scales:
                l_cm = lr * L0
                sig = l_cm / ds
                pad = int(min(n_pts // 5, max(5, round(3.0 * sig))))
                Bt_l = np.column_stack([gaussian_filter1d(Bt[:, c], sigma=sig, mode="nearest") for c in range(3)])
                Bm = np.linalg.norm(Bt_l, axis=1)
                bh = Bt_l / np.maximum(Bm[:, None], 1e-12)
                ksc = np.linalg.norm(np.gradient(bh, ds, axis=0), axis=1)
                kh = (ksc * (B_rms / np.maximum(Bm, 1e-12)) * l_cm)[pad:n_pts - pad]
                kh_all[lr].append(kh)
        for lr in scales:
            arr = np.concatenate(kh_all[lr])
            C_med = float(np.median(arr) / s3d[lr]["median"])
            arr_d = arr / C_med
            out.append({
                "theta_deg": th_deg, "l_over_L0": lr, "C_med": C_med,
                "Pb1_raw_ratio": float(np.mean(0.5 * np.exp(-2.0 / np.maximum(arr, 1e-12))) / s3d[lr]["Pbirm_b1"]),
                "Pb1_deb_ratio": float(np.mean(0.5 * np.exp(-2.0 / np.maximum(arr_d, 1e-12))) / s3d[lr]["Pbirm_b1"]),
                "Pb05_raw_ratio": float(np.mean(0.5 * np.exp(-1.0 / np.maximum(arr, 1e-12))) / s3d[lr]["Pbirm_b05"]),
                "Pb05_deb_ratio": float(np.mean(0.5 * np.exp(-1.0 / np.maximum(arr_d, 1e-12))) / s3d[lr]["Pbirm_b05"]),
                "Pgt1_raw_ratio": float(np.mean(arr > 1.0) / max(s3d[lr]["Pgt1"], 1e-30)),
                "Pgt1_deb_ratio": float(np.mean(arr_d > 1.0) / max(s3d[lr]["Pgt1"], 1e-30)),
                "Pgt1_3d": float(s3d[lr]["Pgt1"]),
            })
    return out


def main():
    t0 = time.time()
    cache = os.path.join(SCRIPT_DIR, "data_cache")
    with open(os.path.join(cache, "intervals_summary.json")) as f:
        summ = json.load(f)
    with open(os.path.join(cache, "results_all.json")) as f:
        res = json.load(f)
    profs = np.load(os.path.join(cache, "intervals_profiles.npz"))

    print("Running D1: 108-point round-trip & GLE 71 direct VFP...", flush=True)
    d1 = run_D1_roundtrip_and_wind(summ, profs, res)
    print(f"  Max round-trip rel err across {d1['n_normal_roots']} normal roots: {d1['max_roundtrip_rel_err']:.3e} "
          f"(inversions={d1['n_b05_b1_inversions']}, ceiling fallbacks={len(d1['special_roots'])})", flush=True)
    for row in d1["gle71_direct_vfp_f1"]:
        print(f"  GLE71 direct VFP f=1 at {row['E_keV']:.0f} keV: pt96={row['lam_f1_pt96_AU']:.4f} AU, harm96={row['lam_f1_harm96_AU']:.4f} AU", flush=True)

    print("\nRunning D2: PSP pitch-angle resonance-dip harmonic face homogenization...", flush=True)
    d2 = run_D2_harmonic_psp(summ, profs, res)
    for r in d2["psp_slab_harmonic"]:
        print(f"  {r['interval']:14s} E={r['E_keV']:6.0f} keV: f_pt={r['f_pt']*100:6.2f}% -> f_harm={r['f_harm_1024_96']*100:6.2f}% "
              f"| Nmu(96->192)={r['nmu_shift_96_to_192_pct']:+.2f}% | Ns(1024->2048)={r['ns_shift_1024_to_2048_pct']:+.2f}%", flush=True)
    max_iso = max(abs(x["diff_pct"]) for x in d2["isotropic_curv_invariance"])
    print(f"  Max isotropic curvature pt96 vs harm96 diff: {max_iso:.3f}%", flush=True)

    print("\nRunning D3: Sharp-step de-biasing & interpolation sensitivity on Wind...", flush=True)
    d3 = run_D3_step_sensitivity(summ, profs, res)
    for name in ["wind_20220402", "wind_20110809"]:
        print(f"  {name}:")
        for r in d3[name]:
            c10 = r["by_C"]["1.0"]
            c14 = r["by_C"]["1.4"]
            c16 = r["by_C"]["1.6"]
            print(f"    E={r['E_keV']:6.0f} keV: C=1.0 step_log/lin={c10['step_log']:.3f}/{c10['step_lin']:.3f} | "
                  f"C=1.4 step_log/lin={c14['step_log']:.3f}/{c14['step_lin']:.3f} | "
                  f"C=1.6 b1={c16['b1_log']:.3f}, step_log/lin={c16['step_log']:.3f}/{c16['step_lin']:.3f}", flush=True)

    print("\nRunning D4: 3D synthetic-field tail recovery under C_med rescaling (N=128, 120 tracks)...", flush=True)
    d4 = run_D4_3d_tail_recovery()
    for r in d4:
        print(f"  th={r['theta_deg']:4.0f} deg, l/L0={r['l_over_L0']:.2f} (C={r['C_med']:.2f}): "
              f"Pb1 {r['Pb1_raw_ratio']:.2f}->{r['Pb1_deb_ratio']:.2f}x | "
              f"Pb05 {r['Pb05_raw_ratio']:.2f}->{r['Pb05_deb_ratio']:.2f}x | "
              f"P>1 {r['Pgt1_raw_ratio']:.2f}->{r['Pgt1_deb_ratio']:.2f}x (3D={r['Pgt1_3d']:.2e})", flush=True)

    out_path = os.path.join(cache, "diagnostics_summary.json")
    payload = {"runtime_sec": round(time.time() - t0, 2), "D1": d1, "D2": d2, "D3": d3, "D4": d4}
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nSaved {out_path} in {payload['runtime_sec']:.1f} s.", flush=True)


if __name__ == "__main__":
    main()
