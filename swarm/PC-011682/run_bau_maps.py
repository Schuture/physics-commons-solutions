#!/usr/bin/env python3
"""
Focused, zero-noise production run of 3+2 leptogenesis QKE propagation -> sigma(Y_B)/|Y_B|
using the verified numba kernel from bau_propagation.py with component-wise tolerances
(rtol=1e-7, atol=1e-10 on r_N, atol_mu=1e-15 on mu_d, z_cut_factor=7.0), plus explicit
zcf=7 vs zcf=12 convergence check on benchmark points.

Directly produces:
1. 2407.10560 Fig. 5-6 viability check (IH & NH, mu=0.1, 0.01, 0.001, incl. extreme flavour hierarchy)
2. Regime-by-regime joint posterior propagation across (Mbar, U^2, Delta M) for NH & IH:
   - SHiP oscillation-resolvable strip (M=0.75, 1.0, 1.5 GeV, mu << dM^EW/M)
   - FCC-ee oscillation-resolvable strip (below, AT, and above dM^EW = 753 ueV IH / 41.7 meV NH!)
   - Blind intermediate desert (1e-11 < mu < 1e-4)
   - IH 0nu beta beta 100x non-observation cancellation band (mu = mu_c, M = 0.75, 1.0, 2.0, 5.0 GeV)
     with exact NME shift (M(0) in [2.0, 3.5], g_1^{pipi} in [0.17, 0.36]) & sigma(delta) = 15 deg
   - IH 0nu beta beta signal detection (T_{1/2} = 1e28 y) + kinematic dM (10%) with discrete lambda -> -lambda jump!
3. Clean 2D (Mbar, mu) Re(omega)-blindness map at U^2 = 1e-8 (NH & IH) and U^2 = 3e-8 (SHiP overlap).
4. Dedicated convergence check (rtol/atol_mu and z_cut_factor) at representative points.
"""
import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hnl_rates as hr
import qke_leptogenesis as qk
import bb_inversion as bbi
import bau_propagation as bp


def yb(ord_, M, mu, rw, U2, eta, delta=None, rtol=1e-8, atol=1e-10, atol_mu=1e-16, zcf=8.0):
    im_w = hr.im_w_from_U2(ord_, M, U2, mu=mu, re_w=rw)
    if im_w <= 0.0:
        return np.nan
    Ms, Y = qk.seesaw_to_symmetric_phase(ord_, M, mu, rw, im_w, eta, delta=delta, include_EW_shift=True)
    return bp.solve_qke_fast(Y, Ms[0], Ms[1], rtol=rtol, atol=atol, atol_mu=atol_mu, z_cut_factor=zcf)


def main():
    t0 = time.time()
    os.makedirs(".tmp/PC-011682", exist_ok=True)
    os.makedirs("submission/PC-011682/data", exist_ok=True)
    fmaps = np.load("submission/PC-011682/data/fisher_maps.npz")

    def get_dm_info(ord_, Mbar, U2, dM_eV):
        ld, lu = np.log10(dM_eV), np.log10(U2)
        if Mbar <= 4.8:
            Ms, lUs, lds = fmaps["ship_M"], fmaps["ship_logU2"], fmaps["ship_logdM"]
            cr = fmaps["ship_IH"] if ord_ == "IH" else fmaps["ship_NH"]
            sm = fmaps["ship_sm_IH"] if ord_ == "IH" else fmaps["ship_sm_NH"]
            sd = fmaps["ship_sd_IH"] if ord_ == "IH" else fmaps["ship_sd_NH"]
            src = "osc_SHiP"
        else:
            Ms, lUs, lds = fmaps["fcc_M"], fmaps["fcc_logU2"], fmaps["fcc_logdM"]
            cr = fmaps["fcc_IH_100"] if ord_ == "IH" else fmaps["fcc_NH_100"]
            sm = fmaps["fcc_sm_IH_100"] if ord_ == "IH" else fmaps["fcc_sm_NH_100"]
            sd = fmaps["fcc_sd_IH_100"] if ord_ == "IH" else fmaps["fcc_sd_NH_100"]
            src = "osc_FCCee"
        i = int(np.argmin(np.abs(Ms - Mbar)))
        j = int(np.argmin(np.abs(lUs - lu)))
        k = int(np.argmin(np.abs(lds - ld)))
        if sm[i, j, k] >= 3.0 and sd[i, j, k] >= 3.0 and cr[i, j, k] <= 0.5:
            return float(cr[i, j, k]), src
        return None, "blind"

    # 1. Convergence check on ALL 3 regimes (one refinement beyond relied-upon (1e-8, 1e-16, zcf=8))
    print("=== 1. CONVERGENCE CHECK (LSODA, component-wise atol_mu) ===", flush=True)
    conv_rows = []
    for lbl, ord_, M, U2, mu, eta, rw in [
        ("SHiP_IH_1GeV", "IH", 1.0, 3e-8, 5e-16, 1.35, 0.7),
        ("FCCee_IH_14GeV_EW", "IH", 14.0, 1e-8, 5.38e-14, 1.35, 0.7),
        ("FCCee_NH_14GeV_EW", "NH", 14.0, 1e-8, 2.98e-12, 0.50, 0.7),
    ]:
        vals = []
        for rtol, amu, zcf in [(1e-6, 1e-14, 4.0), (1e-7, 1e-15, 6.0), (1e-8, 1e-16, 8.0), (1e-9, 1e-17, 14.0)]:
            v = yb(ord_, M, mu, rw, U2, eta, rtol=rtol, atol=1e-10, atol_mu=amu, zcf=zcf)
            vals.append({"rtol": rtol, "atol_mu": amu, "zcf": zcf, "YB": float(v)})
        rel_8_14 = abs(vals[2]["YB"] - vals[3]["YB"]) / max(abs(vals[3]["YB"]), 1e-30)
        conv_rows.append({"label": lbl, "sweeps": vals, "rel_relied_vs_refined": float(rel_8_14)})
        print(f"  {lbl:20s}: " + "  ".join(f"({x['rtol']:.0e},z={x['zcf']:.0f}):{x['YB']:+.5e}" for x in vals) + f"  rel(8 vs 14)={rel_8_14:.2e}", flush=True)

    # 2. Check 2407.10560 Fig. 6 viability (using both NuFIT 6.0 best-fit delta AND extreme IH delta=0, eta=pi/2)
    print("\n=== 2. 2407.10560 VIABILITY CHECK (|Y_B| >= 5e-11) ===", flush=True)
    viab_rows = []
    configs_v = [
        ("IH", 0.1, 2.0, 1e-8, 1.5707, 0.0, 0.8),       # 2407 Fig 6 IH mu=0.1 viable window
        ("IH", 0.1, 0.5, 1e-8, 1.5707, 0.0, 0.8),       # 2407 Fig 6 IH mu=0.1 M<0.8 excluded
        ("IH", 0.01, 1.0, 1e-8, 1.5707, 0.0, 0.8),      # 2407 Fig 6 IH mu=0.01 viable
        ("IH", 0.001, 1.0, 3e-8, 1.5707, 0.0, 0.8),     # 2407 Fig 6 IH mu=0.001 viable
        ("IH", 0.001, 5.0, 1e-8, 1.35, None, 0.8),      # NuFIT 6.0 bf delta=285 deg
        ("NH", 0.1, 2.0, 1e-8, 0.5, None, 0.8),         # 2407 Fig 6 NH mu=0.1 excluded!
        ("NH", 0.1, 1.0, 1e-9, 0.5, None, 0.8),         # 2407 Fig 6 NH mu=0.1 excluded!
        ("NH", 0.01, 1.0, 1e-8, 0.5, None, 0.8),        # NH mu=0.01
        ("NH", 0.001, 2.0, 1e-8, 0.5, None, 0.8),       # NH mu=0.001
        ("NH", 0.001, 5.0, 1e-8, 0.5, None, 0.8),       # NH mu=0.001
    ]
    for ord_, mu, M, U2, eta, dlt, rw in configs_v:
        v = yb(ord_, M, mu, rw, U2, eta, delta=dlt, zcf=8.0)
        # Also test max over 4 rw values
        v_max = max(abs(yb(ord_, M, mu, r, U2, eta, delta=dlt, zcf=8.0)) for r in [0.0, 0.785, 1.571, 2.356])
        row = {"ord": ord_, "mu": mu, "M_GeV": M, "U2": U2, "eta": eta, "delta": dlt, "max_abs_YB": float(v_max), "viable_5e11": bool(v_max >= 5e-11)}
        viab_rows.append(row)
        print(f"  {ord_} mu={mu:.0e} M={M:3.1f} U2={U2:.0e} eta={eta:.3f} d={'bf' if dlt is None else dlt}: max|YB|={v_max:.3e} viable={row['viable_5e11']}", flush=True)

    # 3. Full joint error propagation across all 4 regimes (NH & IH)
    print("\n=== 3. JOINT ERROR PROPAGATION -> sigma(Y_B)/|Y_B| (ALL REGIMES, NH & IH) ===", flush=True)
    # Representative points including viable |Y_B| ~ O(1e-11 - 1e-10)
    prop_pts = [
        # (tag, ord, M, U2, mu, eta, rw)
        ("SHiP_IH_osc",       "IH", 0.75, 3e-8, 5e-16, 1.35, 0.7),
        ("SHiP_IH_osc",       "IH", 1.0,  3e-8, 5e-16, 1.35, 0.7),
        ("SHiP_IH_osc",       "IH", 1.5,  3e-8, 3e-16, 1.35, 0.7),
        ("SHiP_IH_osc_hiU",   "IH", 1.0,  1e-7, 1e-15, 1.35, 0.7),
        ("SHiP_IH_desert",    "IH", 1.0,  3e-8, 1e-10, 1.35, 0.7),
        ("SHiP_NH_osc",       "NH", 1.0,  3e-8, 5e-16, 0.50, 0.7),
        ("SHiP_NH_osc_e2",    "NH", 1.0,  3e-8, 5e-16, 1.00, 0.7),
        ("SHiP_NH_desert",    "NH", 1.0,  3e-8, 1e-10, 0.50, 0.7),
        ("FCCee_IH_belowEW",  "IH", 14.0, 1e-8, 7e-15, 1.35, 0.7),
        ("FCCee_IH_atEW",     "IH", 14.0, 1e-8, 5.38e-14, 1.35, 0.7), # dM_phys = 753 ueV = dM^EW!
        ("FCCee_IH_aboveEW",  "IH", 14.0, 1e-8, 1e-12, 1.35, 0.7),
        ("FCCee_IH_desert",   "IH", 14.0, 1e-8, 1e-8,  1.35, 0.7),
        ("FCCee_IH_5GeV_osc", "IH", 5.0,  3e-8, 1e-14, 1.35, 0.7),
        ("FCCee_IH_30GeV_bl", "IH", 30.0, 1e-8, 1e-14, 1.35, 0.7),
        ("FCCee_IH_30GeV_EW", "IH", 30.0, 1e-8, 2.51e-14, 1.35, 0.7),
        ("FCCee_NH_belowEW",  "NH", 14.0, 1e-8, 7e-15, 0.50, 0.7),
        ("FCCee_NH_atEW",     "NH", 14.0, 1e-8, 2.98e-12, 0.50, 0.7), # dM_phys = 41.7 meV = dM^EW!
        ("FCCee_NH_aboveEW",  "NH", 14.0, 1e-8, 2e-11, 0.50, 0.7),
        ("FCCee_NH_desert",   "NH", 14.0, 1e-8, 1e-8,  0.50, 0.7),
        ("FCCee_NH_5GeV_osc", "NH", 5.0,  3e-8, 1e-14, 0.50, 0.7),
    ]
    prop_out = []
    rws_6 = np.linspace(0.0, np.pi, 6, endpoint=False)
    for tag, ord_, M, U2, mu, eta, rw in prop_pts:
        dlt = hr.NUFIT60[ord_]["delta"]
        dM_eV = mu * M * 1e9
        sig_dm_rel, src = get_dm_info(ord_, M, U2, dM_eV)
        y0 = yb(ord_, M, mu, rw, U2, eta, delta=dlt)
        den = max(abs(y0), 1e-30)
        y_rws = np.array([yb(ord_, M, mu, r, U2, eta, delta=dlt) for r in rws_6])
        sig_rw = float(np.std(y_rws) / den)
        flip = bool(np.min(y_rws) * np.max(y_rws) < 0)
        sig_M = abs(yb(ord_, M * 1.005, mu, rw, U2, eta, delta=dlt) - y0) / den
        sig_U = abs(yb(ord_, M, mu, rw, U2 * 1.01, eta, delta=dlt) - y0) / den
        # sigma(eta) from 1% (e,mu), 5% (tau) flavor-fraction measurement
        frac = hr.flavor_fractions_leading(ord_, eta, delta=dlt)
        df = (hr.flavor_fractions_leading(ord_, eta + 1e-3, delta=dlt) - hr.flavor_fractions_leading(ord_, eta - 1e-3, delta=dlt)) / 2e-3
        sig_f = np.maximum(np.array([0.01, 0.01, 0.05]) * frac, 1e-6)
        sig_eta_rad = min(0.5, 1.0 / np.sqrt(max(float(np.sum((df / sig_f) ** 2)), 1e-12)))
        sig_eta = 0.5 * abs(yb(ord_, M, mu, rw, U2, eta + sig_eta_rad, delta=dlt) - yb(ord_, M, mu, rw, U2, eta - sig_eta_rad, delta=dlt)) / den
        sig_d15 = 0.5 * abs(yb(ord_, M, mu, rw, U2, eta, delta=dlt + np.deg2rad(15.0)) - yb(ord_, M, mu, rw, U2, eta, delta=dlt - np.deg2rad(15.0))) / den
        if sig_dm_rel is not None:
            sig_dm = 0.5 * abs(yb(ord_, M, mu * (1.0 + sig_dm_rel), rw, U2, eta, delta=dlt) - yb(ord_, M, mu * max(1e-6, 1.0 - sig_dm_rel), rw, U2, eta, delta=dlt)) / den
            tot_best = float(np.sqrt(sig_rw ** 2 + sig_dm ** 2 + sig_M ** 2 + sig_U ** 2 + sig_eta ** 2))
            tot_real = float(np.sqrt(tot_best ** 2 + sig_d15 ** 2))
        else:
            sig_dm, tot_best, tot_real = None, None, None
        row = {
            "tag": tag, "ord": ord_, "M_GeV": M, "U2": U2, "mu": mu, "dM_eV": dM_eV,
            "eta": eta, "dm_source": src, "sigma_dM_rel": sig_dm_rel,
            "YB": float(y0), "YB_rw_range": [float(y_rws.min()), float(y_rws.max())],
            "sig_rw": sig_rw, "flip_rw": flip,
            "sig_M": float(sig_M), "sig_U": float(sig_U),
            "sig_eta_rad": float(sig_eta_rad), "sig_eta": float(sig_eta),
            "sig_delta15": float(sig_d15),
            "sig_dM": float(sig_dm) if sig_dm is not None else None,
            "tot_best": tot_best, "tot_real": tot_real,
            "pred_50pct_best": bool(tot_best is not None and tot_best <= 0.5 and not flip),
            "pred_50pct_real": bool(tot_real is not None and tot_real <= 0.5 and not flip),
        }
        prop_out.append(row)
        tb = f"{tot_best:.3f}" if tot_best is not None else "blind"
        tr = f"{tot_real:.3f}" if tot_real is not None else "blind"
        print(
            f"  {tag:18s} ({src:9s}): YB={y0:+.2e} sig_rw={sig_rw:.3f}(f={int(flip)}) "
            f"sig_eta={sig_eta:.3f} sig_d15={sig_d15:.3f} best={tb} real={tr}",
            flush=True,
        )

    # 4. IH 0nu beta beta 100x non-observation cancellation band (mu = mu_c, exact!)
    #    AND IH 0nu beta beta detection (T1/2 = 1e28 y) + kinematic dM (10%) with lambda -> -lambda!
    print("\n=== 4. IH 0nu beta beta CANCELLATION BAND (T1/2 > 3.8e28 y) & DETECTION DEGENERACY ===", flush=True)
    mbb_lim_100 = bbi.mbar_limit_from_T12(hr.BB_PARAMS["136Xe"]["T_100x"], "136Xe")
    bb_cancel_rows = []
    for M, U2, eta in [(0.75, 1e-7, 1.35), (1.0, 1e-7, 1.35), (1.0, 3e-7, 1.35), (2.0, 3e-7, 1.35), (5.0, 3e-7, 1.35), (1.0, 1e-7, 0.50)]:
        dlt = hr.NUFIT60["IH"]["delta"]
        frac = hr.flavor_fractions_leading("IH", eta, delta=dlt)
        Ue2 = frac[0] * U2
        m_light, U_pmns = hr.light_masses_and_pmns("IH", eta, delta=dlt)
        mbb_c = np.sum((U_pmns[0, :] ** 2) * m_light)
        mbb_abs = abs(mbb_c)
        a0, am, ap = bbi.A_and_Ap(M, "136Xe")
        c1, c2 = abs(1.0 - am / a0), 0.5 * M * M * abs(ap / a0)
        mu_c = (mbb_abs * c1) / (c2 * Ue2)
        if mu_c > 0.2:
            print(f"  M={M} U2={U2:.0e} eta={eta}: mu_c={mu_c:.3f} > 0.2 (skip)", flush=True)
            continue
        arg_mbb = np.angle(mbb_c)
        s12, c12 = np.sqrt(hr.NUFIT60["IH"]["s12_2"]), np.sqrt(1.0 - hr.NUFIT60["IH"]["s12_2"])
        fc = np.sqrt(m_light[0]) * c12 + 1j * np.sqrt(m_light[1]) * np.exp(1j * eta) * s12
        phi_ih = float(np.angle(np.exp(-1j * arg_mbb) * fc * fc))
        rw_c = (-0.5 * phi_ih) % np.pi
        lam_max = float(np.arcsin(min(1.0, mbb_lim_100 / (mbb_abs * c1))))
        dmu_exp = float(mbb_lim_100 / (mbb_abs * c1))
        mucs = []
        for m0v in [2.0, 2.7, 3.5]:
            for g1v in [0.17, 0.36]:
                a0v, amv, apv = bbi.A_and_Ap(M, "136Xe", M0_override=m0v, g1_pp_override=g1v)
                mucs.append((mbb_abs * abs(1.0 - amv / a0v)) / (0.5 * M * M * abs(apv / a0v) * Ue2))
        dmu_nme = float(0.5 * (max(mucs) - min(mucs)) / np.mean(mucs))
        yc = yb("IH", M, mu_c, rw_c, U2, eta, delta=dlt)
        den = max(abs(yc), 1e-30)
        s_lam = 0.5 * abs(yb("IH", M, mu_c, rw_c + 0.5 * lam_max, U2, eta, delta=dlt) - yb("IH", M, mu_c, rw_c - 0.5 * lam_max, U2, eta, delta=dlt)) / den
        s_mue = 0.5 * abs(yb("IH", M, mu_c * (1.0 + dmu_exp), rw_c, U2, eta, delta=dlt) - yb("IH", M, mu_c * max(1e-3, 1.0 - dmu_exp), rw_c, U2, eta, delta=dlt)) / den
        s_mun = 0.5 * abs(yb("IH", M, mu_c * (1.0 + dmu_nme), rw_c, U2, eta, delta=dlt) - yb("IH", M, mu_c * max(1e-3, 1.0 - dmu_nme), rw_c, U2, eta, delta=dlt)) / den
        s_d15 = 0.5 * abs(yb("IH", M, mu_c, rw_c, U2, eta, delta=dlt + np.deg2rad(15.0)) - yb("IH", M, mu_c, rw_c, U2, eta, delta=dlt - np.deg2rad(15.0))) / den
        # Check kinematic dM=10% case (and lambda -> -lambda detection at T1/2 = 1e28 y => |mbar| = 7.2 meV)
        mbar_det = bbi.mbar_limit_from_T12(1e28, "136Xe")
        cos_lam = np.clip((mbb_abs ** 2 * c1 ** 2 + (c2 * mu_c * Ue2) ** 2 - mbar_det ** 2) / (2.0 * mbb_abs * c1 * c2 * mu_c * Ue2), -1.0, 1.0)
        lam_det = float(np.arccos(cos_lam))
        rw_p = (0.5 * (lam_det - phi_ih)) % np.pi
        rw_m = (0.5 * (-lam_det - phi_ih)) % np.pi
        yb_lp = yb("IH", M, mu_c, rw_p, U2, eta, delta=dlt)
        yb_lm = yb("IH", M, mu_c, rw_m, U2, eta, delta=dlt)
        deg_split = float(abs(yb_lp - yb_lm) / max(0.5 * (abs(yb_lp) + abs(yb_lm)), 1e-30))
        deg_flip = bool(yb_lp * yb_lm < 0)
        tot_best = float(np.sqrt(s_lam ** 2 + s_mue ** 2))
        tot_real = float(np.sqrt(s_lam ** 2 + s_mue ** 2 + s_mun ** 2 + s_d15 ** 2))
        row = {
            "M_GeV": M, "U2": U2, "Ue2": float(Ue2), "eta": eta, "mu_c": float(mu_c), "dM_c_MeV": float(mu_c * M * 1e3),
            "YB_c": float(yc), "lam_max_deg": float(np.rad2deg(lam_max)), "dmu_exp": dmu_exp, "dmu_nme": dmu_nme,
            "s_lam": float(s_lam), "s_mu_exp": float(s_mue), "s_mu_nme": float(s_mun), "s_delta15": float(s_d15),
            "tot_best": tot_best, "tot_real": tot_real,
            "det_1e28_lam_deg": float(np.rad2deg(lam_det)), "det_YB_plus": float(yb_lp), "det_YB_minus": float(yb_lm),
            "det_deg_split": deg_split, "det_deg_flips_sign": deg_flip,
        }
        bb_cancel_rows.append(row)
        print(
            f"  M={M:3.2f} U2={U2:.0e} eta={eta:.2f} mu_c={mu_c:.2e} ({row['dM_c_MeV']:5.1f} MeV): "
            f"YB_c={yc:+.2e} s_lam={s_lam:.3f} s_mue={s_mue:.3f} s_mun={s_mun:.3f} s_d15={s_d15:.3f} "
            f"best={tot_best:.3f} real={tot_real:.3f} | det(1e28): lam=+-{row['det_1e28_lam_deg']:.1f}deg split={deg_split:.2f} flip={int(deg_flip)}",
            flush=True,
        )

    # 5. Clean 2D (Mbar, mu) Re(omega)-blindness map at U^2 = 1e-8 (NH & IH, zero noise!)
    print("\n=== 5. 2D (Mbar, mu) Re(omega)-BLINDNESS MAP (U^2 = 1e-8) ===", flush=True)
    map_rows = []
    rws_4 = [0.0, np.pi / 4.0, np.pi / 2.0, 3.0 * np.pi / 4.0]
    for ord_, eta_m in [("IH", 1.35), ("NH", 0.50)]:
        for M in [1.0, 2.0, 5.0, 14.0, 30.0]:
            for mu in [1e-16, 1e-14, 5.3e-14, 3e-12, 1e-9, 1e-6, 1e-3]:
                ybs = np.array([yb(ord_, M, mu, r, 1e-8, eta_m, zcf=8.0) for r in rws_4])
                mean_abs = float(np.mean(np.abs(ybs)))
                sig_rw = float(np.std(ybs) / max(mean_abs, 1e-30))
                flip = bool(np.min(ybs) * np.max(ybs) < 0)
                src = get_dm_info(ord_, M, 1e-8, mu * M * 1e9)[1]
                row = {
                    "ord": ord_, "M_GeV": M, "mu": mu, "dM_eV": mu * M * 1e9, "U2": 1e-8, "dm_source": src,
                    "YB_min": float(ybs.min()), "YB_max": float(ybs.max()), "sig_rw": sig_rw, "flip": flip,
                    "rw_insensitive_50pct": bool(sig_rw <= 0.5 and not flip),
                }
                map_rows.append(row)
                print(
                    f"  {ord_} M={M:4.1f} mu={mu:.1e} ({src:9s}): YB=[{ybs.min():+.2e},{ybs.max():+.2e}] sig_rw={sig_rw:.3f} f={int(flip)}",
                    flush=True,
                )

    out = {
        "convergence": conv_rows,
        "viability_2407": viab_rows,
        "propagation": prop_out,
        "bb_cancel_and_detection": bb_cancel_rows,
        "re_w_blindness_map_U2_1e8": map_rows,
        "runtime_s": float(time.time() - t0),
    }
    with open(".tmp/PC-011682/bau_final.json", "w") as f:
        json.dump(out, f, indent=2)
    with open("submission/PC-011682/data/bau_final.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
