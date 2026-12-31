#!/usr/bin/env python3
"""Fast vertical-profile and full-RH+ comparison diagnostic for the converged 1D column (~90 s).

Produces:
  - data/multiz_profiles_and_rh_sweep.json
  - figs/fig6_multiz_profiles_and_rh_comparison.png

Computes:
  1. Full 7-point RH+ sweep (0.10..0.90) of the converged 1D multi-layer column (N_z = 12)
     directly compared against the single-box SCE-MBL and exact sign-reversal thresholds RH*.
  2. Explicit 12-h vertical profiles z/h_c -> (M_f(z), M_c(z), v_t(z), F_P(z)) at N_z = 24
     for dry (RH+ = 10%) and humid (RH+ = 90%) regimes, quantifying why resolving vertical
     settling and adiabatic structure reduces CSA magnitudes relative to the single-box model.
  3. Fine-grained dry a2 threshold sweep (a2 = 18, 19, 20, 21) in the converged 1D column (N_z = 12).
  4. Exact 12-h discrete flux-form MBL total-water and enthalpy conservation of the coupled
     1D multi-layer column (N_z = 12, RH+ = 50%).
  5. Physical parameter ablations (F0 = 45 W m^-2, rg_c = 1.6/3.2 um, dtheta_l = 6.5/10.5 K,
     t_end = 24 h) directly inside the converged 1D column (N_z = 12) at RH+ = 10% and 90%.

Run with:
  export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  python3 -B verify_multiz_profiles.py
"""
import json
import math
import os
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import process_model as PM

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(OUT_DIR, "data")
FIG_DIR = os.path.join(OUT_DIR, "figs")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


def pct(a, b):
    return (a / max(b, 1e-6) - 1.0) * 100.0


def cross_log(L00, L10, L01, L11):
    return math.log(max(L11, 1e-6) * max(L00, 1e-6) / (max(L10, 1e-6) * max(L01, 1e-6)))


def find_zero(xs, ys):
    for i in range(len(ys) - 1):
        if ys[i] * ys[i + 1] <= 0.0 and ys[i] != ys[i + 1]:
            frac = -ys[i] / (ys[i + 1] - ys[i])
            return float(xs[i] + frac * (xs[i + 1] - xs[i]))
    return None


def run_multiz_with_profiles(Nf_cm3, Nc_cm3, RH_plus, nz=24, n_bins=36, dt_sce=10.0, a2=32.0, cK_turb=0.08):
    """Run converged 1D column (exact same physics as run_coupled_mbl_multiz) and return final vertical profiles."""
    hc0_target = 360.0; h0 = 800.0; theta_l0 = 288.5; dtheta_l_init = 8.5
    D_div = 3.75e-6; F0 = 70.0; kappa_r = 85.0; SST = 291.5; U10 = 7.0; f_ad = 0.75
    A0 = 0.20; v0_sed = 0.014; t_end_h = 12.0; dt_mbl = 60.0; rg_c = 2.4e-6

    zb0 = max(50.0, h0 - hc0_target)
    p_b = PM.P0 * math.exp(-PM.G * zb0 / (PM.RD * (theta_l0 - 0.5 * (PM.G / PM.CP) * zb0)))
    qt0 = PM.qsat(theta_l0 * PM.exner(p_b), p_b)
    r_edges = np.geomspace(1.0e-6, 1.0e-3, n_bins + 1)
    m_edges = (4.0 / 3.0) * math.pi * PM.RHO_W * r_edges ** 3
    m_cent = np.sqrt(m_edges[:-1] * m_edges[1:])
    r_cent = (3.0 * m_cent / (4.0 * math.pi * PM.RHO_W)) ** (1.0 / 3.0)
    dlnm = math.log(m_cent[1] / m_cent[0])
    K, vt = PM.build_kernel(r_cent, 283.0, 92000.0, 0)
    Nd_f, _, rwc, ncb, _, _ = PM.activate_bimodal_parcel(Nf_cm3, Nc_cm3, T0=284.5, p0=95000.0, w=0.5, rg_c=rg_c)
    sc_n = PM._project_coarse_to_bins(rwc, ncb, r_cent, m_cent)
    _, _, _, ql_top0, _, p_top0 = PM.cloud_base_and_lwp(theta_l0, qt0, h0, f_ad=f_ad)
    theta_lp_inv = theta_l0 + dtheta_l_init
    qtp = RH_plus * PM.qsat((theta_lp_inv + 0.004 * 450.0) * PM.exner(p_top0 - 5000.0), p_top0 - 5000.0)

    rho_0 = 1.15; h, qt, tl = h0, qt0, theta_l0
    M_z = np.zeros((nz, n_bins))
    for j in range(nz):
        lwc_j = max(1e-5, rho_0 * ql_top0 * ((j + 0.5) / nz))
        rf = (3.0 * lwc_j / (4.0 * math.pi * PM.RHO_W * max(Nd_f, 1e5))) ** (1.0 / 3.0)
        x = r_cent / max(rf / 1.0757, 1e-6)
        mj = np.where(x < 4.0, (x ** 16) * np.exp(-13.0 * np.minimum(x, 4.0)) * dlnm, 0.0)
        mj[r_cent >= 22e-6] = 0.0
        mj *= max(lwc_j - np.sum(sc_n * m_cent), 0.2 * lwc_j) / max(np.sum(mj), 1e-30)
        M_z[j] = mj + sc_n * m_cent

    n_steps = int(round(t_end_h * 3600.0 / dt_mbl))
    n_sub = max(1, int(round(dt_mbl / dt_sce)))
    dt_s = dt_mbl / n_sub
    qs_sst = PM.qsat(SST, PM.P0)
    lwc_prof = np.empty(nz)
    P_last = vt_last = 0.0
    for _ in range(n_steps):
        zb, hc, lwp, ql_top, _, p_top = PM.cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
        dFR = F0 * (1.0 - math.exp(-kappa_r * max(lwp, 0.0)))
        F_th = 1.2e-3 * U10 * (SST - tl); F_q = 1.2e-3 * U10 * (qs_sst - qt)
        B_rad = 1.15 * dFR / (rho_0 * PM.CP); B_sfc = 0.5 * (F_th + 0.608 * tl * F_q)
        w_star = ((PM.G / tl) * 0.5 * max(1e-4, B_rad + B_sfc) * h) ** (1.0 / 3.0)
        Kz_cur = cK_turb * w_star * h
        if hc > 20.0 and lwp > 1e-4:
            dz = hc / nz
            for j in range(nz):
                lwc_prof[j] = rho_0 * ql_top * ((j + 0.5) / nz)
            tau_rep = max(hc / 0.45, 600.0)
            p_acc = 0.0
            for _ in range(n_sub):
                p_sub, vt_eff, M_z = PM.multiz_sce_step(
                    M_z, K, vt, m_cent, r_cent, dlnm, dz, lwc_prof,
                    Nd_f, sc_n, dt_s, tau_rep, 0.45, Kz_cur, 0
                )
                p_acc += p_sub
            P_cb = p_acc / n_sub
        else:
            P_cb = vt_eff = 0.0
        f_evap = min(0.65, 0.25 * (zb / 400.0) / (1.0 + (P_cb * 86400.0 / 0.5) ** 0.5)) if P_cb > 0 else 0.0
        P_s = P_cb * (1.0 - f_evap); P_evap = P_cb * f_evap
        tl_p = theta_lp_inv + 0.004 * (h - h0)
        dtv, E_rev, E_evap = PM.buoyancy_reversal(tl, qt, tl_p, qtp, p_top)
        phi_sed = 1.0 / (1.0 + vt_eff / v0_sed) if hc > 20.0 else 1.0
        A_eff = A0 * (1.0 + a2 * phi_sed * (E_rev + 0.6 * E_evap))
        B_stab = 0.8 * (zb / max(h, 100.0)) * (PM.LV * P_evap / (rho_0 * PM.CP))
        w_e = min(0.03, A_eff * max(0.0, B_rad + B_sfc - B_stab) / max(dtv, 0.5))
        h = max(200.0, h + (w_e - D_div * h) * dt_mbl)
        qt += ((F_q + w_e * (qtp - qt) - P_s / rho_0) / h) * dt_mbl
        tl += ((F_th + w_e * (tl_p - tl) - dFR / (rho_0 * PM.CP) + (PM.LV / PM.CP) * (P_s / rho_0)) / h) * dt_mbl
        P_last, vt_last = P_cb, vt_eff

    _, hc, lwp, ql_top, _, _ = PM.cloud_base_and_lwp(tl, qt, h, f_ad=f_ad)
    # Verify exact consistency with run_coupled_mbl_multiz
    wc = 1.0 / (1.0 + np.exp(-(r_cent * 1e6 - 24.0) / 2.0))
    esc = np.where(r_cent * 1e6 > 10.0, 1.0 / (1.0 + np.exp(-(r_cent * 1e6 - 31.0) / 4.0)), 0.0)
    z_norm = ((np.arange(nz) + 0.5) / nz).tolist()
    Mf_gm3 = (np.sum(M_z * (1.0 - wc)[None, :], axis=1) * 1e3).tolist()
    Mc_gm3 = (np.sum(M_z * wc[None, :], axis=1) * 1e3).tolist()
    vt_cms = (np.sum(M_z * vt[None, :], axis=1) / np.maximum(np.sum(M_z, axis=1), 1e-20) * 100.0).tolist()
    Fp_mmd = (np.sum(M_z * (esc * vt)[None, :], axis=1) * 86400.0).tolist()
    return {
        "L_gm2": lwp * 1e3, "hc_m": hc, "P_cb_mmd": P_last * 86400.0, "vt_top_cms": vt_last * 100.0,
        "z_norm": z_norm, "Mf_gm3": Mf_gm3, "Mc_gm3": Mc_gm3, "vt_cms": vt_cms, "Fp_mmd": Fp_mmd,
    }


def main():
    t0 = time.time()
    out = {}

    # 1. Full 7-point RH+ sweep in converged 1D column (Nz=12, cK=0.08, K=36, dt_sce=10s)
    rh_pts = [0.10, 0.25, 0.40, 0.50, 0.65, 0.80, 0.90]
    rh_sweep = []
    print("[1] Full 7-point RH+ sweep in converged 1D column (Nz=12)")
    for rh in rh_pts:
        r00 = PM.run_coupled_mbl_multiz(180, 0.005, rh, nz=12)
        r10 = PM.run_coupled_mbl_multiz(600, 0.005, rh, nz=12)
        r01 = PM.run_coupled_mbl_multiz(180, 0.50, rh, nz=12)
        r11 = PM.run_coupled_mbl_multiz(600, 0.50, rh, nz=12)
        row = {
            "RH_plus": rh, "nz": 12,
            "L00": r00["L_gm2"], "L10": r10["L_gm2"], "L01": r01["L_gm2"], "L11": r11["L_gm2"],
            "dFA_loC": pct(r10["L_gm2"], r00["L_gm2"]), "dFA_hiC": pct(r11["L_gm2"], r01["L_gm2"]),
            "dCSA_loF": pct(r01["L_gm2"], r00["L_gm2"]), "dCSA_hiF": pct(r11["L_gm2"], r10["L_gm2"]),
            "cross": cross_log(r00["L_gm2"], r10["L_gm2"], r01["L_gm2"], r11["L_gm2"]),
        }
        rh_sweep.append(row)
        print(f"  RH+={rh:.2f}: L00={row['L00']:5.1f} dFA={row['dFA_loC']:+6.1f}%/{row['dFA_hiC']:+6.1f}% "
              f"dCSA={row['dCSA_loF']:+6.1f}%/{row['dCSA_hiF']:+6.1f}% x={row['cross']:+.3f}")

    rh_star_1d = {
        "RH_star_FA_loC": find_zero(rh_pts, [r["dFA_loC"] for r in rh_sweep]),
        "RH_star_FA_hiC": find_zero(rh_pts, [r["dFA_hiC"] for r in rh_sweep]),
        "RH_star_CSA_loF": find_zero(rh_pts, [r["dCSA_loF"] for r in rh_sweep]),
        "RH_star_CSA_hiF": find_zero(rh_pts, [r["dCSA_hiF"] for r in rh_sweep]),
    }
    print("  1D column reversal thresholds:", {k: round(v * 100, 1) for k, v in rh_star_1d.items()})
    out["multiz_rh_sweep_nz12"] = rh_sweep
    out["multiz_rh_star_nz12"] = rh_star_1d

    # 2. Explicit 12-h vertical profiles at Nz=24 (dry RH+=10% and humid RH+=90%)
    print("\n[2] 12-h vertical profiles at Nz=24 (RH+=10% and 90%)")
    profiles = {}
    for tag, rh in [("RH10", 0.10), ("RH90", 0.90)]:
        p_lo = run_multiz_with_profiles(180, 0.005, rh, nz=24)
        p_hi = run_multiz_with_profiles(180, 0.50, rh, nz=24)
        # Cross-check exact consistency with run_coupled_mbl_multiz
        ref_lo = PM.run_coupled_mbl_multiz(180, 0.005, rh, nz=24)
        assert abs(p_lo["L_gm2"] - ref_lo["L_gm2"]) < 1e-11
        profiles[tag] = {"loFA_loCSA": p_lo, "loFA_hiCSA": p_hi}
        print(f"  {tag} loCSA: L={p_lo['L_gm2']:.1f}, Mc(base/top)={p_lo['Mc_gm3'][0]:.4f}/{p_lo['Mc_gm3'][-1]:.4f} g/m3, "
              f"vt(base/top)={p_lo['vt_cms'][0]:.2f}/{p_lo['vt_cms'][-1]:.2f} cm/s, Fp(base/mid)={p_lo['Fp_mmd'][0]:.2f}/{p_lo['Fp_mmd'][12]:.2f} mm/d")
        print(f"  {tag} hiCSA: L={p_hi['L_gm2']:.1f}, Mc(base/top)={p_hi['Mc_gm3'][0]:.4f}/{p_hi['Mc_gm3'][-1]:.4f} g/m3, "
              f"vt(base/top)={p_hi['vt_cms'][0]:.2f}/{p_hi['vt_cms'][-1]:.2f} cm/s, Fp(base/mid)={p_hi['Fp_mmd'][0]:.2f}/{p_hi['Fp_mmd'][12]:.2f} mm/d")
    out["vertical_profiles_nz24"] = profiles

    # 3. Fine-grained dry a2 threshold sweep in converged 1D column (Nz=12, RH+=10%)
    print("\n[3] Fine dry a2 threshold sweep in converged 1D column (Nz=12, RH+=10%)")
    a2_fine = []
    for a2_v in [18.0, 19.0, 20.0, 21.0]:
        r00 = PM.run_coupled_mbl_multiz(180, 0.005, 0.10, nz=12, a2=a2_v)
        r10 = PM.run_coupled_mbl_multiz(600, 0.005, 0.10, nz=12, a2=a2_v)
        r01 = PM.run_coupled_mbl_multiz(180, 0.50, 0.10, nz=12, a2=a2_v)
        r11 = PM.run_coupled_mbl_multiz(600, 0.50, 0.10, nz=12, a2=a2_v)
        row = {
            "a2": a2_v, "nz": 12, "RH_plus": 0.10, "L00": r00["L_gm2"],
            "dFA_loC": pct(r10["L_gm2"], r00["L_gm2"]), "dFA_hiC": pct(r11["L_gm2"], r01["L_gm2"]),
            "dCSA_loF": pct(r01["L_gm2"], r00["L_gm2"]), "dCSA_hiF": pct(r11["L_gm2"], r10["L_gm2"]),
            "cross": cross_log(r00["L_gm2"], r10["L_gm2"], r01["L_gm2"], r11["L_gm2"]),
        }
        a2_fine.append(row)
        print(f"  a2={a2_v:4.1f}: L00={row['L00']:5.1f} dFA={row['dFA_loC']:+6.1f}%/{row['dFA_hiC']:+6.1f}% "
              f"dCSA={row['dCSA_loF']:+6.1f}%/{row['dCSA_hiF']:+6.1f}% x={row['cross']:+.3f}")
    out["multiz_dry_a2_fine_nz12"] = a2_fine

    # 4. Exact 12-h discrete flux-form MBL water & enthalpy conservation for coupled 1D column (Nz=12, RH+=50%)
    print("\n[4] Coupled 1D column (Nz=12, RH+=50%) discrete MBL water & enthalpy conservation")
    nz_k = 12; n_bins_k = 36; dt_mbl = 60.0; dt_sce = 10.0; h0 = 800.0; hc0 = 360.0
    tl0 = 288.5; dtl0 = 8.5; D_div = 3.75e-6; F0 = 70.0; kr = 85.0; SST = 291.5; U10 = 7.0; rho_0 = 1.15
    zb0 = h0 - hc0
    p_b = PM.P0 * math.exp(-PM.G * zb0 / (PM.RD * (tl0 - 0.5 * (PM.G / PM.CP) * zb0)))
    qt0 = PM.qsat(tl0 * PM.exner(p_b), p_b)
    _, _, _, ql0, _, pt0 = PM.cloud_base_and_lwp(tl0, qt0, h0, f_ad=0.75)
    qtp = 0.50 * PM.qsat((tl0 + dtl0 + 0.004 * 450.0) * PM.exner(pt0 - 5000.0), pt0 - 5000.0)
    r_ed = np.geomspace(1e-6, 1e-3, n_bins_k + 1)
    m_ed = (4.0 / 3.0) * math.pi * PM.RHO_W * r_ed ** 3
    m_ct = np.sqrt(m_ed[:-1] * m_ed[1:])
    r_ct = (3.0 * m_ct / (4.0 * math.pi * PM.RHO_W)) ** (1.0 / 3.0)
    dlnm = math.log(m_ct[1] / m_ct[0])
    K_k, vt_k = PM.build_kernel(r_ct, 283.0, 92000.0, 0)
    Ndf, _, rwc, ncb, _, _ = PM.activate_bimodal_parcel(180.0, 0.50, T0=284.5, p0=95000.0, w=0.5, rg_c=2.4e-6)
    scn = PM._project_coarse_to_bins(rwc, ncb, r_ct, m_ct)
    Mz = np.zeros((nz_k, n_bins_k))
    for j in range(nz_k):
        lwc_j = max(1e-5, rho_0 * ql0 * ((j + 0.5) / nz_k))
        rf = (3.0 * lwc_j / (4.0 * math.pi * PM.RHO_W * max(Ndf, 1e5))) ** (1.0 / 3.0)
        xj = r_ct / max(rf / 1.0757, 1e-6)
        mj = np.where(xj < 4.0, (xj ** 16) * np.exp(-13.0 * np.minimum(xj, 4.0)) * dlnm, 0.0)
        mj[r_ct >= 22e-6] = 0.0
        mj *= max(lwc_j - np.sum(scn * m_ct), 0.2 * lwc_j) / max(np.sum(mj), 1e-30)
        Mz[j] = mj + scn * m_ct
    h, qt, tl = h0, qt0, tl0
    qs_sst = PM.qsat(SST, PM.P0)
    W0 = rho_0 * h0 * qt0; H0 = rho_0 * PM.CP * h0 * tl0
    fsum = hsum = 0.0
    lwc_p = np.empty(nz_k)
    for _ in range(720):
        zb, hc, lwp, qlt, _, ptop = PM.cloud_base_and_lwp(tl, qt, h, f_ad=0.75)
        dFR = F0 * (1.0 - math.exp(-kr * max(lwp, 0.0)))
        Fth = 1.2e-3 * U10 * (SST - tl); Fq = 1.2e-3 * U10 * (qs_sst - qt)
        B_rad = 1.15 * dFR / (rho_0 * PM.CP); B_sfc = 0.5 * (Fth + 0.608 * tl * Fq)
        w_star = ((PM.G / tl) * 0.5 * max(1e-4, B_rad + B_sfc) * h) ** (1.0 / 3.0)
        Kz_cur = 0.08 * w_star * h
        dz = hc / nz_k
        for j in range(nz_k):
            lwc_p[j] = rho_0 * qlt * ((j + 0.5) / nz_k)
        p_acc = 0.0
        for _ in range(6):
            psub, vte, Mz = PM.multiz_sce_step(Mz, K_k, vt_k, m_ct, r_ct, dlnm, dz, lwc_p, Ndf, scn, dt_sce, max(hc / 0.45, 600.0), 0.45, Kz_cur, 0)
            p_acc += psub
        Pcb = p_acc / 6.0
        fe = min(0.65, 0.25 * (zb / 400.0) / (1.0 + (Pcb * 86400.0 / 0.5) ** 0.5)) if Pcb > 0 else 0.0
        Ps = Pcb * (1.0 - fe); Pev = Pcb * fe
        tlp = tl0 + dtl0 + 0.004 * (h - h0)
        dtv, Er, Ee = PM.buoyancy_reversal(tl, qt, tlp, qtp, ptop)
        B_stab = 0.8 * (zb / max(h, 100.0)) * (PM.LV * Pev / (rho_0 * PM.CP))
        we = min(0.03, 0.20 * (1.0 + 32.0 * (1.0 / (1.0 + vte / 0.014)) * (Er + 0.6 * Ee)) * max(0.0, B_rad + B_sfc - B_stab) / max(dtv, 0.5))
        fsum += (rho_0 * (Fq + we * qtp - D_div * h * qt) - Ps) * dt_mbl
        hsum += (rho_0 * PM.CP * (Fth + we * tlp - D_div * h * tl) - dFR + PM.LV * Ps) * dt_mbl
        h = max(200.0, h + (we - D_div * h) * dt_mbl)
        qt += ((Fq + we * (qtp - qt) - Ps / rho_0) / h) * dt_mbl
        tl += ((Fth + we * (tlp - tl) - dFR / (rho_0 * PM.CP) + (PM.LV / PM.CP) * (Ps / rho_0)) / h) * dt_mbl
    rel_w = abs((rho_0 * h * qt - W0) - fsum) / W0
    rel_h = abs((rho_0 * PM.CP * h * tl - H0) - hsum) / H0
    assert rel_w < 1e-13 and rel_h < 1e-13
    print(f"  PASS: coupled 1D-col MBL water rel_err={rel_w:.2e}, enthalpy rel_err={rel_h:.2e}")
    out["multiz_mbl_conservation"] = {"water_rel_err": rel_w, "enthalpy_rel_err": rel_h}

    # 5. Physical parameter ablations directly inside converged 1D column (Nz=12, RH+=10% & 90%)
    print("\n[5] Physical parameter ablations in converged 1D column (Nz=12, RH+=10% & 90%)")
    abl_cases = [
        ("diurnal_F0_45", {"F0": 45.0}),
        ("rg_c_1.6um", {"rg_c": 1.6e-6}),
        ("rg_c_3.2um", {"rg_c": 3.2e-6}),
        ("dtheta_6.5K", {"dtheta_l_init": 6.5}),
        ("dtheta_10.5K", {"dtheta_l_init": 10.5}),
        ("t_end_24h", {"t_end_h": 24.0}),
    ]
    abl_rows = []
    for cname, kw in abl_cases:
        entry = {"case": cname}
        for rh in [0.10, 0.90]:
            r00 = PM.run_coupled_mbl_multiz(180, 0.005, rh, nz=12, **kw)
            r10 = PM.run_coupled_mbl_multiz(600, 0.005, rh, nz=12, **kw)
            r01 = PM.run_coupled_mbl_multiz(180, 0.50, rh, nz=12, **kw)
            r11 = PM.run_coupled_mbl_multiz(600, 0.50, rh, nz=12, **kw)
            entry[f"RH{rh:.2f}"] = {
                "L00": r00["L_gm2"],
                "dFA_loC": pct(r10["L_gm2"], r00["L_gm2"]), "dFA_hiC": pct(r11["L_gm2"], r01["L_gm2"]),
                "dCSA_loF": pct(r01["L_gm2"], r00["L_gm2"]), "dCSA_hiF": pct(r11["L_gm2"], r10["L_gm2"]),
                "cross": cross_log(r00["L_gm2"], r10["L_gm2"], r01["L_gm2"], r11["L_gm2"]),
            }
        abl_rows.append(entry)
        p10, p90 = entry["RH0.10"], entry["RH0.90"]
        print(f"  {cname:14s} | RH.10: L00={p10['L00']:4.1f} FA={p10['dFA_loC']:+5.1f}/{p10['dFA_hiC']:+5.1f}% CSA={p10['dCSA_loF']:+5.1f}/{p10['dCSA_hiF']:+5.1f}% | "
              f"RH.90: L00={p90['L00']:5.1f} FA={p90['dFA_loC']:+5.1f}/{p90['dFA_hiC']:+5.1f}% CSA={p90['dCSA_loF']:+5.1f}/{p90['dCSA_hiF']:+5.1f}%")
    out["multiz_physical_ablations_nz12"] = abl_rows
    out["elapsed_s"] = time.time() - t0

    out_json = os.path.join(DATA_DIR, "multiz_profiles_and_rh_sweep.json")
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_json} (elapsed {out['elapsed_s']:.1f} s)")

    # Generate Figure 6: 1D column vs single-box full RH+ comparison + vertical profiles
    res_main = json.load(open(os.path.join(DATA_DIR, "results.json")))
    t2h = res_main["tier2_kernels"]["hall_like"]
    rh_pct = [r["RH_plus"] * 100 for r in rh_sweep]

    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))

    # Panel (a): Single-box vs Converged 1D column (Nz=12) FA & CSA across RH+
    ax = axes[0]
    ax.axhline(0, color="k", lw=0.8)
    ax.axvspan(40, 60, color="gold", alpha=0.14)
    ax.plot(rh_pct, [r["dFA_loC"] for r in t2h], "o-", lw=1.7, color="tab:blue", label="1-box FA (lo CSA)")
    ax.plot(rh_pct, [r["dFA_loC"] for r in rh_sweep], "s--", lw=1.7, color="navy", label="1D col FA (lo CSA)")
    ax.plot(rh_pct, [r["dCSA_loF"] for r in t2h], "o-", lw=1.7, color="tab:orange", label="1-box CSA (lo FA)")
    ax.plot(rh_pct, [r["dCSA_loF"] for r in rh_sweep], "s--", lw=1.7, color="darkred", label="1D col CSA (lo FA)")
    ax.set_xlabel("Cloud-top RH$_+$ (%)")
    ax.set_ylabel("$\\Delta$LWP / LWP (%)")
    ax.set_title("(a) 1-Box vs Converged 1D Column ($N_z=12$)")
    ax.legend(fontsize=7.3, loc="upper left")

    # Panel (b): Dry (RH+=10%) vertical profiles of v_t(z) and M_c(z)
    ax = axes[1]
    p10_lo = profiles["RH10"]["loFA_loCSA"]
    p10_hi = profiles["RH10"]["loFA_hiCSA"]
    z = p10_lo["z_norm"]
    ax.plot(p10_lo["vt_cms"], z, "o-", lw=1.8, color="tab:blue", label="$v_t(z)$ lo CSA")
    ax.plot(p10_hi["vt_cms"], z, "s-", lw=1.8, color="tab:red", label="$v_t(z)$ hi CSA")
    ax.axvline(1.10, color="tab:blue", ls=":", lw=1.2, label="1-box $v_t$ lo CSA")
    ax.axvline(3.31, color="tab:red", ls=":", lw=1.2, label="1-box $v_t$ hi CSA")
    ax.set_xlabel("Mass-weighted fall speed $v_t(z)$ (cm s$^{-1}$)")
    ax.set_ylabel("Normalized cloud height $z / h_c$")
    ax.set_title("(b) Dry RH$_+=10\\%$ Vertical $v_t(z)$ ($N_z=24$)")
    ax.legend(fontsize=7.3, loc="best")

    # Panel (c): Humid (RH+=90%) vertical profiles of M_f, M_c, and rain flux F_P(z)
    ax = axes[2]
    p90_lo = profiles["RH90"]["loFA_loCSA"]
    p90_hi = profiles["RH90"]["loFA_hiCSA"]
    ax.plot(p90_lo["Fp_mmd"], z, "o-", lw=1.8, color="tab:blue", label="$F_P(z)$ lo CSA (mm/d)")
    ax.plot(p90_hi["Fp_mmd"], z, "s--", lw=1.8, color="tab:red", label="$F_P(z)$ hi CSA (mm/d)")
    ax2 = ax.twiny()
    ax2.plot(p90_lo["Mf_gm3"], z, "^:", lw=1.4, color="tab:cyan", label="$M_f(z)$ lo CSA (g m$^{-3}$)")
    ax2.plot(p90_hi["Mc_gm3"], z, "v:", lw=1.4, color="tab:orange", label="$M_c(z)$ hi CSA (g m$^{-3}$)")
    ax2.set_xlabel("LWC $M_f, M_c$ (g m$^{-3}$)", fontsize=9)
    ax.set_xlabel("Rain flux $F_P(z)$ (mm d$^{-1}$)")
    ax.set_title("(c) Humid RH$_+=90\\%$ Flux & LWC ($N_z=24$)")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=6.8, loc="lower right", framealpha=0.92)

    fig.tight_layout()
    fig_path = os.path.join(FIG_DIR, "fig6_multiz_profiles_and_rh_comparison.png")
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)
    print(f"Saved {fig_path}")


if __name__ == "__main__":
    main()
