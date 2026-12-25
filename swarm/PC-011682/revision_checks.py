#!/usr/bin/env python3
"""
Targeted revision checks addressing PC-011682 independent verification (#66/#67):
1. Exact SHiP A_{ab}^{LNV}(tau) Re(omega) SNR ceiling (both Im omega >= 0 and Im omega >= 1,
   fine eta grid, both [35, 85] m and [5, 55] m, both (a,b)-tagged and b-only).
2. Exhaustive SHiP Window 1 (Mbar, U^2, dM) EW-lock audit (IH & NH, tight rtol=1e-8,
   atol=1e-10, atol_mu=1e-16, zcf=8.0, plus zcf=12 check on suppressed |Y_B| < 1e-13),
   explicitly pinning the Mbar in [0.5, 1.5] GeV, U^2 <= 1e-7 safe region vs Mbar = 2-3 GeV
   high-U^2 strong-washout breakdown, and comparing 4-pt / 6-pt / 16-pt Re(omega) grids.
3. NuFIT 6.0 exact Table 1 audit [arXiv:2410.05380v1]:
   - IC19 w/o SK-atm (hardcoded NO s12^2=0.308)
   - IC19 w/o SK-atm (exact NO s12^2=0.307)
   - True IC24 w/ SK-atm (NO: s23^2=0.470, s13^2=0.02215, delta=212, dm3l^2=+2.513e-3;
                          IO: s23^2=0.550, s13^2=0.02231, delta=274, dm3l^2=-2.484e-3)
   on dM^EW, SHiP benchmarks, M=2 GeV U^2=3e-7, and IH 100x 0nu beta beta cancellation band.
4. Persist yb_obs_matched benchmarks, FCC-ee M=14 GeV low-U^2 comparison (IH 5.6e-9 vs NH 1e-8),
   1-loop heavy self-energy scale, and 0nu beta beta framing reconciliation (eta=1.35 vs mbb_mid).
"""
import copy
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

NUFIT60_IC19_EXACT = {
    "NH": {"s12_2": 0.307, "s13_2": 0.02195, "s23_2": 0.561, "dm21_2": 7.49e-5, "dm3l_2": 2.534e-3, "delta": np.deg2rad(177.0)},
    "IH": {"s12_2": 0.308, "s13_2": 0.02224, "s23_2": 0.562, "dm21_2": 7.49e-5, "dm3l_2": -2.510e-3, "delta": np.deg2rad(285.0)},
}

NUFIT60_IC24_SK = {
    "NH": {"s12_2": 0.308, "s13_2": 0.02215, "s23_2": 0.470, "dm21_2": 7.49e-5, "dm3l_2": 2.513e-3, "delta": np.deg2rad(212.0)},
    "IH": {"s12_2": 0.308, "s13_2": 0.02231, "s23_2": 0.550, "dm21_2": 7.49e-5, "dm3l_2": -2.484e-3, "delta": np.deg2rad(274.0)},
}

IC19_HARDCODED = copy.deepcopy(hr.NUFIT60)


def set_nufit(params):
    hr.NUFIT60["NH"] = copy.deepcopy(params["NH"])
    hr.NUFIT60["IH"] = copy.deepcopy(params["IH"])


def yb_solve(ord_, M, mu, rw, U2, eta, delta=None, rtol=1e-8, atol=1e-10, atol_mu=1e-16, zcf=8.0):
    im_w = hr.im_w_from_U2(ord_, M, U2, mu=mu, re_w=rw)
    if im_w <= 0.0:
        return np.nan
    Ms, Y = qk.seesaw_to_symmetric_phase(ord_, M, mu, rw, im_w, eta, delta=delta, include_EW_shift=True)
    return float(bp.solve_qke_fast(Y, Ms[0], Ms[1], rtol=rtol, atol=atol, atol_mu=atol_mu, z_cut_factor=zcf))


def compute_ship_Aab_ceiling(L_min=35.0, L_max=85.0, N_pot=6.0e20):
    out = []
    etas = np.linspace(0.0, np.pi, 40, endpoint=False)
    for ord_ in ["NH", "IH"]:
        for y_min in [0.0, 1.0]:
            best_tagged = None
            best_btag = None
            for Mbar in [0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0]:
                p_mean = 30.0 if Mbar <= 1.9 else 40.0
                # Log-normal momentum quadrature (32 pts) matching osc_fisher_mle.py
                sig_lnp = 0.65
                mu_lnp = np.log(p_mean) - 0.5 * sig_lnp ** 2
                xs, ws = np.polynomial.hermite.hermgauss(32)
                ps = np.exp(mu_lnp + np.sqrt(2.0) * sig_lnp * xs)
                ws = ws / np.sqrt(np.pi)
                for logU2 in np.linspace(-13.0, -5.0, 81):
                    U2 = 10.0 ** logU2
                    y = hr.im_w_from_U2(ord_, Mbar, U2)
                    if y < y_min:
                        continue
                    for eta in etas:
                        frac = hr.flavor_fractions_leading(ord_, eta)
                        U_a = frac * U2
                        ctau = hr.hnl_ctau_m(Mbar, 0.5 * U_a)
                        if ctau <= 0.0 or not np.isfinite(ctau):
                            continue
                        L_decs = (ps / Mbar) * ctau
                        P_det = float(np.sum(ws * (np.exp(-L_min / L_decs) - np.exp(-L_max / L_decs))))
                        # Total produced HNL decays in vessel (using same visible BR proxy as hnl_rates.py: 0.55)
                        # Note ship_produced_hnls already includes geom_acc = 0.10 (calibrated vs 1912.05520 Fig. 10).
                        N_det = float(hr.ship_produced_hnls(Mbar, U_a, N_pot=N_pot) * P_det * 0.55)
                        m, U = hr.light_masses_and_pmns(ord_, eta)
                        i1, i2 = (1, 2) if ord_ == "NH" else (0, 1)
                        z = U[:, i1] * np.sqrt(m[i1]) - 1j * U[:, i2] * np.sqrt(m[i2])
                        w = U[:, i1] * np.sqrt(m[i1]) + 1j * U[:, i2] * np.sqrt(m[i2])
                        q = np.conj(z) * w / np.maximum(np.abs(z) ** 2, 1e-60)
                        # Check exact bound using f_a f_b (2|w_a|/|z_a| + 2|w_b|/|z_b|)^2 vs fixed-x phase sum
                        c_max_tagged = float(sum(frac[a] * frac[b] * (2.0 * abs(q[a] + q[b])) ** 2 for a in range(3) for b in range(3)))
                        q_avg = np.sum(frac * q)
                        c_max_btag = float(sum(frac[b] * (2.0 * abs(q_avg + q[b])) ** 2 for b in range(3)))
                        snr_tagged = float(np.sqrt(N_det * min(1.0, np.exp(-4.0 * y) * c_max_tagged)))
                        snr_btag = float(np.sqrt(N_det * min(1.0, np.exp(-4.0 * y) * c_max_btag)))
                        if (best_tagged is None) or (snr_tagged > best_tagged["max_SNR"]):
                            best_tagged = {
                                "ord": ord_, "y_min": y_min, "L_min": L_min, "L_max": L_max,
                                "mode": "ab_tagged", "Mbar_GeV": Mbar, "U2": float(U2), "im_w": float(y),
                                "eta": float(eta), "N_det": N_det, "max_SNR": snr_tagged,
                            }
                        if (best_btag is None) or (snr_btag > best_btag["max_SNR"]):
                            best_btag = {
                                "ord": ord_, "y_min": y_min, "L_min": L_min, "L_max": L_max,
                                "mode": "b_tagged", "Mbar_GeV": Mbar, "U2": float(U2), "im_w": float(y),
                                "eta": float(eta), "N_det": N_det, "max_SNR": snr_btag,
                            }
            out.append(best_btag)
            out.append(best_tagged)
    return out


def ship_window1_audit(nufit_label="IC19_hardcoded"):
    # Test representative corners across the full SHiP Table 2.2 strip (both resolved sub-window and M=2-3 GeV high-U^2!)
    rws_6 = np.linspace(0.0, np.pi, 6, endpoint=False)
    pts = [
        # (ord, M, U2, dM_eV, eta, note)
        ("IH", 0.50, 1.0e-7, 1.0e-4, 1.35, "0.5GeV_top"),
        ("IH", 0.75, 3.2e-8, 5.0e-7, 1.35, "0.75GeV_mid"),
        ("IH", 0.75, 1.0e-7, 1.0e-4, 1.35, "0.75GeV_top"),
        ("IH", 1.00, 3.0e-8, 1.0e-4, 1.35, "1.0GeV_top_3e8"),
        ("IH", 1.00, 1.0e-7, 1.0e-4, 1.35, "1.0GeV_top_1e7"),
        ("IH", 1.00, 3.2e-7, 1.0e-4, 1.35, "1.0GeV_top_3e7"),
        ("IH", 1.00, 1.0e-6, 1.0e-4, 1.35, "1.0GeV_top_1e6"),
        ("IH", 1.50, 1.0e-8, 5.0e-7, 1.35, "1.5GeV_YBobs"),
        ("IH", 1.50, 1.0e-7, 1.0e-4, 1.35, "1.5GeV_top_1e7"),
        ("IH", 1.50, 3.2e-7, 1.0e-4, 1.35, "1.5GeV_top_3e7"),
        ("IH", 2.00, 3.2e-7, 1.8e-5, 1.35, "2.0GeV_3e7"),
        ("IH", 2.00, 1.0e-6, 1.8e-5, 1.35, "2.0GeV_1e6"),
        ("IH", 2.00, 3.2e-6, 1.8e-5, 1.35, "2.0GeV_3e6"),
        ("IH", 3.00, 5.6e-7, 5.6e-6, 1.35, "3.0GeV_5.6e7"),
        ("NH", 0.50, 1.0e-7, 1.0e-4, 1.00, "0.5GeV_top"),
        ("NH", 0.75, 3.2e-8, 5.0e-7, 1.00, "0.75GeV_mid"),
        ("NH", 0.75, 1.0e-7, 1.0e-4, 1.00, "0.75GeV_top"),
        ("NH", 1.00, 3.0e-8, 1.0e-4, 1.00, "1.0GeV_top_3e8"),
        ("NH", 1.00, 1.0e-7, 1.0e-4, 1.00, "1.0GeV_top_1e7"),
        ("NH", 1.00, 3.2e-7, 1.0e-4, 1.00, "1.0GeV_top_3e7"),
        ("NH", 1.50, 1.0e-8, 1.0e-4, 1.00, "1.5GeV_top_1e8"),
        ("NH", 1.50, 3.0e-8, 1.0e-4, 1.00, "1.5GeV_top_3e8"),
        ("NH", 1.50, 1.0e-7, 1.0e-4, 1.00, "1.5GeV_top_1e7"),
        ("NH", 1.50, 3.2e-7, 1.0e-4, 1.00, "1.5GeV_top_3e7"),
        ("NH", 2.00, 3.0e-7, 1.8e-5, 1.00, "2.0GeV_3e7"),
        ("NH", 2.00, 5.6e-7, 1.0e-5, 1.00, "2.0GeV_5.6e7"),
        ("NH", 3.00, 1.0e-6, 3.2e-6, 1.00, "3.0GeV_1e6"),
    ]
    rows = []
    for ord_, M, U2, dM_eV, eta, note in pts:
        mu = dM_eV / (M * 1e9)
        ybs = np.array([yb_solve(ord_, M, mu, r, U2, eta, rtol=1e-8, atol=1e-10, atol_mu=1e-16, zcf=8.0) for r in rws_6])
        mean_abs = float(np.mean(np.abs(ybs)))
        sig_rw = float(np.std(ybs) / max(mean_abs, 1e-30))
        flip = bool(np.min(ybs) * np.max(ybs) < 0)
        zcf12_check = None
        if mean_abs < 1e-13:
            ybs12 = np.array([yb_solve(ord_, M, mu, r, U2, eta, rtol=1e-8, atol=1e-10, atol_mu=1e-16, zcf=12.0) for r in [0.0, np.pi / 4.0]])
            zcf12_check = {
                "rw0_z8": float(ybs[0]), "rw0_z12": float(ybs12[0]),
                "rel_diff_rw0": float(abs(ybs[0] - ybs12[0]) / max(abs(ybs12[0]), 1e-30)),
            }
        row = {
            "nufit": nufit_label, "ord": ord_, "M_GeV": M, "U2": U2, "dM_eV": dM_eV, "mu": mu,
            "eta": eta, "note": note, "YB_min": float(ybs.min()), "YB_max": float(ybs.max()),
            "sig_rw_6pt": sig_rw, "flip": flip, "zcf12_check": zcf12_check,
        }
        rows.append(row)
        print(f"  [{nufit_label}] {ord_} {note:14s}: YB=[{ybs.min():+.2e},{ybs.max():+.2e}] sig_rw={sig_rw:.4f} flip={int(flip)}", flush=True)
    return rows


def dm_ew_from_params(ord_):
    # Exact leading symmetric-phase EW shift: dM^EW = sqrt((m1^2+m2^2)...) = (m_a2 - m_a1) * ... Wait: compute directly via exact M_R reconstruction!
    Ms, _ = qk.seesaw_to_symmetric_phase(ord_, 1.0, 0.0, 0.7, 3.0, 1.35, include_EW_shift=True)
    return float((Ms[1] - Ms[0]) * 1e9)  # eV


def nufit_comparison():
    datasets = [
        ("IC19_hardcoded_0308", IC19_HARDCODED),
        ("IC19_exact_0307", NUFIT60_IC19_EXACT),
        ("IC24_with_SK", NUFIT60_IC24_SK),
    ]
    out = {}
    for name, params in datasets:
        set_nufit(params)
        dM_ew_IH_ueV = dm_ew_from_params("IH") * 1e6
        dM_ew_NH_meV = dm_ew_from_params("NH") * 1e3
        ih_1 = yb_solve("IH", 1.0, 5e-16, 0.7, 3e-8, 1.35)
        ih_ybobs = yb_solve("IH", 1.5, 5e-7 / 1.5e9, 0.7, 1e-8, 1.35)
        nh_1_e10 = yb_solve("NH", 1.0, 5e-16, 0.7, 3e-8, 1.00)
        nh_1_e05 = yb_solve("NH", 1.0, 5e-16, 0.7, 3e-8, 0.50)
        nh_2_3e7 = yb_solve("NH", 2.0, 1.8e-5 / 2.0e9, 0.7, 3e-7, 1.00)
        # IH 100x bb_cancel at M=0.75, 1.0, U^2=1e-7, eta=1.35
        mbb_lim_100 = bbi.mbar_limit_from_T12(hr.BB_PARAMS["136Xe"]["T_100x"], "136Xe")
        bb_res = {}
        for M in [0.75, 1.0]:
            dlt = hr.NUFIT60["IH"]["delta"]
            frac = hr.flavor_fractions_leading("IH", 1.35, delta=dlt)
            Ue2 = frac[0] * 1e-7
            m_light, U_pmns = hr.light_masses_and_pmns("IH", 1.35, delta=dlt)
            mbb_c = np.sum((U_pmns[0, :] ** 2) * m_light)
            mbb_abs = abs(mbb_c)
            a0, am, ap = bbi.A_and_Ap(M, "136Xe")
            c1, c2 = abs(1.0 - am / a0), 0.5 * M * M * abs(ap / a0)
            mu_c = (mbb_abs * c1) / (c2 * Ue2)
            arg_mbb = np.angle(mbb_c)
            s12, c12 = np.sqrt(hr.NUFIT60["IH"]["s12_2"]), np.sqrt(1.0 - hr.NUFIT60["IH"]["s12_2"])
            fc = np.sqrt(m_light[0]) * c12 + 1j * np.sqrt(m_light[1]) * np.exp(1.35j) * s12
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
            yc = yb_solve("IH", M, mu_c, rw_c, 1e-7, 1.35, delta=dlt)
            den = max(abs(yc), 1e-30)
            s_lam = 0.5 * abs(yb_solve("IH", M, mu_c, rw_c + 0.5 * lam_max, 1e-7, 1.35, delta=dlt) - yb_solve("IH", M, mu_c, rw_c - 0.5 * lam_max, 1e-7, 1.35, delta=dlt)) / den
            s_mue = 0.5 * abs(yb_solve("IH", M, mu_c * (1 + dmu_exp), rw_c, 1e-7, 1.35, delta=dlt) - yb_solve("IH", M, mu_c * (1 - dmu_exp), rw_c, 1e-7, 1.35, delta=dlt)) / den
            s_mun = 0.5 * abs(yb_solve("IH", M, mu_c * (1 + dmu_nme), rw_c, 1e-7, 1.35, delta=dlt) - yb_solve("IH", M, mu_c * (1 - dmu_nme), rw_c, 1e-7, 1.35, delta=dlt)) / den
            s_d15 = 0.5 * abs(yb_solve("IH", M, mu_c, rw_c, 1e-7, 1.35, delta=dlt + np.deg2rad(15.0)) - yb_solve("IH", M, mu_c, rw_c, 1e-7, 1.35, delta=dlt - np.deg2rad(15.0))) / den
            bb_res[str(M)] = {
                "mu_c": float(mu_c), "dM_c_MeV": float(mu_c * M * 1e3), "mbb_meV": float(mbb_abs * 1e12),
                "lam_max_deg": float(np.rad2deg(lam_max)), "YB_c": float(yc),
                "tot_best": float(np.sqrt(s_lam ** 2 + s_mue ** 2)),
                "tot_real": float(np.sqrt(s_lam ** 2 + s_mue ** 2 + s_mun ** 2 + s_d15 ** 2)),
            }
        # Also test NH M=1.0, U^2=1e-7, dM=1e-4, eta=1.0 and IH M=1.5, U^2=1e-7, dM=1e-4, eta=1.35
        rws_6 = np.linspace(0.0, np.pi, 6, endpoint=False)
        ybs_nh_top = np.array([yb_solve("NH", 1.0, 1e-13, r, 1e-7, 1.00) for r in rws_6])
        ybs_ih_top = np.array([yb_solve("IH", 1.5, 1e-4 / 1.5e9, r, 1e-7, 1.35) for r in rws_6])
        out[name] = {
            "dM_EW_IH_ueV": dM_ew_IH_ueV,
            "dM_EW_NH_meV": dM_ew_NH_meV,
            "SHiP_IH_1GeV": ih_1,
            "SHiP_IH_1p5GeV_YBobs": ih_ybobs,
            "SHiP_NH_1GeV_eta1p0": nh_1_e10,
            "SHiP_NH_1GeV_eta0p5": nh_1_e05,
            "SHiP_NH_2GeV_3e7_eta1p0": nh_2_3e7,
            "SHiP_NH_1GeV_1e7_top_sig_rw": float(np.std(ybs_nh_top) / max(np.mean(np.abs(ybs_nh_top)), 1e-30)),
            "SHiP_IH_1p5GeV_1e7_top_sig_rw": float(np.std(ybs_ih_top) / max(np.mean(np.abs(ybs_ih_top)), 1e-30)),
            "bb_cancel_IH_1e7": bb_res,
        }
        print(
            f"  {name:20s}: dM_EW=(IH {dM_ew_IH_ueV:.2f} ueV, NH {dM_ew_NH_meV:.2f} meV) "
            f"IH1={ih_1:+.3e} NH1(1.0)={nh_1_e10:+.3e} NH1(0.5)={nh_1_e05:+.3e} "
            f"NH2(3e-7)={nh_2_3e7:+.3e} bb1.0={bb_res['1.0']['YB_c']:+.3e} (best={bb_res['1.0']['tot_best']:.3f}, real={bb_res['1.0']['tot_real']:.3f})",
            flush=True,
        )
    set_nufit(IC19_HARDCODED)
    return out


def main():
    t0 = time.time()
    print("=== 1. EXACT SHiP A_{ab}^{LNV}(tau) CEILINGS ===", flush=True)
    ship_ceil = compute_ship_Aab_ceiling(35.0, 85.0) + compute_ship_Aab_ceiling(5.0, 55.0)
    for r in ship_ceil:
        print(f"  [{r['L_min']:.0f},{r['L_max']:.0f}]m {r['ord']} y>={r['y_min']:.0f} {r['mode']:9s}: M={r['Mbar_GeV']} U2={r['U2']:.2e} y={r['im_w']:.2f} N={r['N_det']:.3f} SNR={r['max_SNR']:.4f}", flush=True)

    print("\n=== 2. SHiP WINDOW 1 AUDIT (IC19 hardcoded, rtol=1e-8, atol_mu=1e-16, zcf=8) ===", flush=True)
    win1 = ship_window1_audit("IC19_hardcoded")

    print("\n=== 3. NuFIT 6.0 COMPARISON (IC19_0308 vs IC19_0307 vs IC24_w_SK) ===", flush=True)
    nufit_cmp = nufit_comparison()

    print("\n=== 4. EXTRA PERSISTED CHECKS (YB_obs, FCC-ee 14 GeV low-U^2, 4/6/16-pt rw, 1-loop self-energy) ===", flush=True)
    # 4a. yb_obs_matched (under IC19_hardcoded)
    dlt_ih = hr.NUFIT60["IH"]["delta"]
    yb_obs_pts = [
        ("IH", 1.5, 1e-8, 5e-7, 1.35),
        ("IH", 1.5, 1e-8, 5e-7, 1.10),
        ("NH", 2.0, 1e-8, 2e-4, 0.50),  # mu=1e-13
    ]
    yb_obs_out = []
    rws_6 = np.linspace(0.0, np.pi, 6, endpoint=False)
    for ord_, M, U2, dM_eV, eta in yb_obs_pts:
        mu = dM_eV / (M * 1e9)
        ybs = np.array([yb_solve(ord_, M, mu, r, U2, eta) for r in rws_6])
        dlt = hr.NUFIT60[ord_]["delta"]
        y0 = yb_solve(ord_, M, mu, 0.7, U2, eta, delta=dlt)
        sig_d15 = 0.5 * abs(yb_solve(ord_, M, mu, 0.7, U2, eta, delta=dlt + np.deg2rad(15.0)) - yb_solve(ord_, M, mu, 0.7, U2, eta, delta=dlt - np.deg2rad(15.0))) / max(abs(y0), 1e-30)
        yb_obs_out.append({
            "ord": ord_, "M_GeV": M, "U2": U2, "dM_eV": dM_eV, "mu": mu, "eta": eta,
            "YB_rw07": float(y0), "YB_min": float(ybs.min()), "YB_max": float(ybs.max()),
            "sig_rw": float(np.std(ybs) / max(np.mean(np.abs(ybs)), 1e-30)),
            "flip": bool(np.min(ybs) * np.max(ybs) < 0),
            "sig_delta15": float(sig_d15),
        })
        print(f"  YB_obs {ord_} M={M} U2={U2:.0e} eta={eta}: YB={y0:+.3e} sig_rw={yb_obs_out[-1]['sig_rw']:.4f} sig_d15={sig_d15:.4f}", flush=True)

    # 4b. FCC-ee 14 GeV low-U^2 check (IH 5.6e-9 vs NH 1e-8 at dM=1.8e-6 eV)
    fcc14 = []
    for ord_, U2, eta in [("IH", 5.6e-9, 1.35), ("NH", 1.0e-8, 0.50)]:
        dM_eV = 1.8e-6
        mu = dM_eV / 14e9
        ybs = np.array([yb_solve(ord_, 14.0, mu, r, U2, eta) for r in rws_6])
        row = {
            "ord": ord_, "M_GeV": 14.0, "U2": U2, "dM_eV": dM_eV, "eta": eta,
            "YB_min": float(ybs.min()), "YB_max": float(ybs.max()),
            "sig_rw": float(np.std(ybs) / max(np.mean(np.abs(ybs)), 1e-30)),
            "flip": bool(np.min(ybs) * np.max(ybs) < 0),
        }
        fcc14.append(row)
        print(f"  FCCee14 {ord_} U2={U2:.1e}: YB=[{ybs.min():+.3e},{ybs.max():+.3e}] sig_rw={row['sig_rw']:.4f} flip={int(row['flip'])}", flush=True)

    # 4c. 4-pt vs 6-pt vs 16-pt Re(omega) grid factor on pure sin(2 Re w) (NH M=14, U2=1e-8, mu=1e-13, eta=0.50)
    grid_factors = {}
    for npt in [4, 6, 16]:
        rs = np.linspace(0.0, np.pi, npt, endpoint=False)
        ybs = np.array([yb_solve("NH", 14.0, 1e-13, r, 1e-8, 0.50) for r in rs])
        grid_factors[f"{npt}pt"] = float(np.std(ybs) / np.mean(np.abs(ybs)))
    print(f"  Re(omega) grid std/mean|YB| on NH 14 GeV sin(2 Re w): {grid_factors} (continuous exact: {np.pi / (2.0 * np.sqrt(2.0)):.4f})", flush=True)

    # 4d. 1-loop heavy self-energy scale M^3 U^2 / (4 pi v)^2 (leading Re w-independent)
    self_energy = {}
    for lbl, M, U2 in [("M3_U3e6", 3.0, 3e-6), ("M3_U1e7", 3.0, 1e-7), ("M1_U1e7", 1.0, 1e-7), ("M14_U1e8", 14.0, 1e-8)]:
        se_eV = (M ** 3 * U2 / ((4.0 * np.pi * hr.V_EW) ** 2)) * 1e9
        self_energy[lbl] = {"M_GeV": M, "U2": U2, "scale_eV": float(se_eV)}
    print(f"  1-loop self-energy scale [eV]: {self_energy}", flush=True)

    # 4e. 0nu beta beta mid-value vs eta=1.35 reconciliation
    mbb_lim_100 = bbi.mbar_limit_from_T12(hr.BB_PARAMS["136Xe"]["T_100x"], "136Xe")
    a0, am, ap = bbi.A_and_Ap(1.0, "136Xe")
    c1, c2 = abs(1.0 - am / a0), 0.5 * 1.0 * 1.0 * abs(ap / a0)
    m_ih, U_ih = hr.light_masses_and_pmns("IH", 1.35)
    mbb_e135 = float(abs(np.sum((U_ih[0, :] ** 2) * m_ih)))
    f_e_135 = float(hr.flavor_fractions_leading("IH", 1.35)[0])
    bb_reconcile = {
        "M_GeV": 1.0, "mbb_lim_100x_meV": float(mbb_lim_100 * 1e12),
        "mbb_mid_meV": 33.4, "lam_max_mbb_mid_deg": float(np.rad2deg(np.arcsin(mbb_lim_100 / (33.4e-12 * c1)))),
        "mu_c_Ue2_1e7_mbb_mid": float((33.4e-12 * c1) / (c2 * 1e-7)),
        "eta_1p35_mbb_meV": float(mbb_e135 * 1e12), "eta_1p35_f_e": f_e_135,
        "lam_max_eta1p35_deg": float(np.rad2deg(np.arcsin(mbb_lim_100 / (mbb_e135 * c1)))),
        "mu_c_U2_1e7_eta1p35": float((mbb_e135 * c1) / (c2 * f_e_135 * 1e-7)),
    }

    out = {
        "ship_Aab_tau_ceilings": ship_ceil,
        "ship_window1_audit": win1,
        "nufit_comparison": nufit_cmp,
        "yb_obs_matched": yb_obs_out,
        "fccee_14GeV_lowU2": fcc14,
        "re_w_grid_std_over_mean_abs": grid_factors,
        "continuous_sin2x_std_over_mean_abs": float(np.pi / (2.0 * np.sqrt(2.0))),
        "self_energy_scale_eV": self_energy,
        "bb_reconciliation_1GeV": bb_reconcile,
        "runtime_s": float(time.time() - t0),
    }
    os.makedirs("submission/PC-011682/data", exist_ok=True)
    with open("submission/PC-011682/data/revision_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-011682/data/revision_checks.json in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
