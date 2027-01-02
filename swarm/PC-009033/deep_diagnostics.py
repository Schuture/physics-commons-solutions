#!/usr/bin/env python3
"""
Targeted deep diagnostics for PC-009033:
  A. Inclination-conditioned azimuthal diagnostic (testing azimuthal clustering at
     fixed inclinations {i_k}; secondary diagnostic only, since fixing {i_k} also
     removes the inclination component of any signal from real edge-on planes).
  B. Projected major-axis PA (PA_maj) vs orbital plane line-of-nodes (Omega)
     across Ali+2020, Gillessen+2017, and Consensus2022.
  C. Exact z <-> -z branch autopsy for all 10 z_sign stars + matched-(a,e)
     projected-FOV selection test for the 13 outer bound (a >= 0.5'') stars.
  D. Peissker+2024 13 dusty objects: prolate single-plane vs oblate edge-on
     girdle decomposition + inclination-conditioned Red-plane test.
  E. Hodges-Ajne single-term bug verification & Module 4 f_95 convergence check.
  F. GRAVITY+2026 S301 & Ali+2020 25-deg tilted-pole check (pure isotropic null).
  G. Exact selection-aware Bayes factors B_10, continuous-kappa & 1-deg Phi_0
     checks, and leave-one-out leverage across catalogs.
  H. Veronese-Euclidean RP^2 energy-distance omnibus goodness-of-fit test
     (strictly characteristic on RP^2) vs baseline selection-filtered null,
     plus GRAVITY+2026 S301 and look-elsewhere-corrected 25-deg tilted-pole
     checks under the baseline selection-filtered null.
  I. S42 orbital-evidence audit (GRAVITY+2022a substitution, 2002-2022 sky/RV
     divergence of single-epoch z -> -z mirrors) and conservative reflected-S42
     sensitivity check (single-star flip across t_ref=2005-2022 and full 2^12=4096
     discrete branch enumeration).

Saves structured output to deep_diagnostics.json.
"""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy import optimize, special, stats

import orbit_geom as og
import run_analysis as ra

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "data"
OUT_JSON = HERE / "deep_diagnostics.json"
KAPPA_GRID = np.array([1.0, 2.0, 4.0, 7.0, 12.0, 20.0, 35.0])


def load_csv(name):
    rows = []
    with open(DATA_DIR / name, newline="") as f:
        for r in csv.DictReader(f):
            out = {}
            for k, v in r.items():
                try:
                    out[k] = float(v)
                except ValueError:
                    out[k] = v
            rows.append(out)
    return rows


def extract_normals(rows):
    return og.orbit_normals([r["i_deg"] for r in rows], [r["Omega_deg"] for r in rows])


def run_diag_A_conditional_azimuth(datasets, rng, n_mc=20000):
    """
    Secondary azimuthal-only diagnostic: hold each star's observed inclination i_k
    fixed and randomize only its line of nodes Omega_k ~ Uniform[0, 2*pi).
    This isolates azimuthal concentration at fixed inclinations, but also removes
    the inclination component of any signal that real edge-on planes would produce;
    it is therefore used strictly as a diagnostic alongside the primary
    selection-filtered 3D isotropic null tests in run_analysis.py (Module 7).
    """
    print("\n=== DIAGNOSTIC A: INCLINATION-FIXED AZIMUTHAL DIAGNOSTIC (FIXED {i_k}, RANDOM Omega_k) ===")
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    pa_gp, _ = og.galactic_plane_pa_deg()
    u_gp1 = og.edge_on_plane_normal((pa_gp - 45.0) % 180.0)
    u_gp2 = og.edge_on_plane_normal((pa_gp + 45.0) % 180.0)

    hdr = f"{'Sample':26s} {'N':>2s} | {'p_AliEq(3D->cond)':>18s} {'p_AliFW(3D->cond)':>18s} {'p_GP45(3D->cond)':>17s} | {'p_Bing_c':>8s} {'p_C4_c':>7s} | {'p_Red1_c':>8s}"
    print(hdr)
    print("-" * len(hdr))
    out = {}
    for name, rows in datasets:
        N = len(rows)
        L = extract_normals(rows)
        inc_rad = np.deg2rad([r["i_deg"] for r in rows])
        si = np.sin(inc_rad)
        ci = np.cos(inc_rad)

        # Observed stats
        S_obs, _ = og.bingham_S(L)
        C4_obs = og.hexadecapole_C4(L)
        lrt_ae = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
        lrt_af = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=None)["lrt"]
        lrt_gp = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
        # Single-plane Red disk LRT (w_fixed=0.0 puts 100% weight on u_red!)
        lrt_red1 = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.0)["lrt"]

        # Simulate conditional null: fixed i_k, random Omega_k ~ U[0, 2pi)
        b_list, c4_list, ae_list, af_list, gp_list, r1_list = [], [], [], [], [], []
        # Also compute 3D isotropic p for direct side-by-side comparison
        ae3_list, af3_list, gp3_list = [], [], []
        rem = n_mc
        while rem > 0:
            bs = min(2500, rem)
            Om_sim = rng.uniform(0.0, 2.0 * np.pi, size=(bs, N))
            L_cond = np.stack([
                si[None, :] * np.sin(Om_sim),
                -si[None, :] * np.cos(Om_sim),
                np.broadcast_to(ci[None, :], (bs, N)),
            ], axis=-1)
            b_list.append(og.bingham_S_batch(L_cond))
            c4_list.append(og.hexadecapole_C4_batch(L_cond))
            ae_list.append(og.two_watson_lrt_batch(L_cond, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14))
            af_list.append(og.two_watson_lrt_batch(L_cond, u_black, u_red, KAPPA_GRID, w_fixed=None, n_em=14))
            gp_list.append(og.two_watson_lrt_batch(L_cond, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5, n_em=14))
            r1_list.append(og.two_watson_lrt_batch(L_cond, u_black, u_red, KAPPA_GRID, w_fixed=0.0, n_em=14))

            L_iso = og.sample_isotropic_normals(rng, bs, N)
            ae3_list.append(og.two_watson_lrt_batch(L_iso, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14))
            af3_list.append(og.two_watson_lrt_batch(L_iso, u_black, u_red, KAPPA_GRID, w_fixed=None, n_em=14))
            gp3_list.append(og.two_watson_lrt_batch(L_iso, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5, n_em=14))
            rem -= bs

        p_bc = float(np.mean(np.concatenate(b_list) >= S_obs))
        p_c4c = float(np.mean(np.concatenate(c4_list) >= C4_obs))
        p_aec = float(np.mean(np.concatenate(ae_list) >= lrt_ae))
        p_afc = float(np.mean(np.concatenate(af_list) >= lrt_af))
        p_gpc = float(np.mean(np.concatenate(gp_list) >= lrt_gp))
        p_r1c = float(np.mean(np.concatenate(r1_list) >= lrt_red1))
        p_ae3 = float(np.mean(np.concatenate(ae3_list) >= lrt_ae))
        p_af3 = float(np.mean(np.concatenate(af3_list) >= lrt_af))
        p_gp3 = float(np.mean(np.concatenate(gp3_list) >= lrt_gp))

        out[name] = dict(
            N=N,
            p_ali_eq_3d=round(p_ae3, 4), p_ali_eq_cond=round(p_aec, 4),
            p_ali_fw_3d=round(p_af3, 4), p_ali_fw_cond=round(p_afc, 4),
            p_gp45_3d=round(p_gp3, 4), p_gp45_cond=round(p_gpc, 4),
            p_bing_cond=round(p_bc, 4), p_C4_cond=round(p_c4c, 4),
            p_red1_cond=round(p_r1c, 4),
        )
        print(f"{name:26s} {N:2d} | {p_ae3:6.4f} -> {p_aec:6.4f}   | {p_af3:6.4f} -> {p_afc:6.4f}   | {p_gp3:6.4f} -> {p_gpc:6.4f}  | {p_bc:8.4f} {p_c4c:7.4f} | {p_r1c:8.4f}")
    return out


def run_diag_B_pa_vs_omega(g17, ali, cons, p_short, rng):
    """
    Compare sky-projected ellipse major-axis PA (PA_maj) vs true orbital plane
    line-of-nodes (Omega) across Ali+2020, Gillessen+2017, and Consensus2022.
    """
    print("\n=== DIAGNOSTIC B: PROJECTED ELLIPSE PA (PA_maj) VS LINE-OF-NODES (Omega) ===")
    pa_gp, _ = og.galactic_plane_pa_deg()
    phi_gp45 = pa_gp - 45.0
    out = {}
    sets = [
        ("Ali20_noCWD7", [r for r in ali if int(r["is_cwd"]) == 0]),
        ("G17_noCWD8", [r for r in g17 if int(r["is_cwd"]) == 0]),
        ("Consensus22_noCWD8", [r for r in cons if int(r["is_cwd"]) == 0]),
        ("Consensus22_noCWD8_early", [r for r in cons if int(r["is_cwd"]) == 0 and r["sp_type"] == "e"]),
        ("Consensus22_noCWD8_a<0.5", [r for r in cons if int(r["is_cwd"]) == 0 and 0 < r["a_as"] < 0.5]),
        ("Consensus22+PShort_noCWD", [r for r in (cons + p_short) if int(r["is_cwd"]) == 0]),
    ]
    for name, rows in sets:
        # Exclude hyperbolic S111 from ellipse PA_maj (a < 0, e > 1)
        bound = [r for r in rows if r["e"] < 1.0 and r["a_as"] > 0]
        pa_maj = np.array([og.projected_ellipse_pa_deg(r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"]) for r in bound])
        Om = np.array([r["Omega_deg"] for r in bound])
        inc_rad = np.deg2rad([r["i_deg"] for r in bound])

        r4_pa = og.rayleigh_m(pa_maj, m=4)
        r4_om = og.rayleigh_m(Om, m=4)
        r4_om_w = og.rayleigh_m(Om, m=4, weights=np.sin(inc_rad)**2)
        u_pa = og.rao_spacing_U(np.mod(2.0 * pa_maj, 360.0))
        u_om = og.rao_spacing_U(np.mod(2.0 * Om, 360.0))
        # Exact MC Rao p
        sims = og.rao_spacing_U_batch(rng.uniform(0.0, 360.0, size=(50000, len(bound))))
        p_rao_pa = float(np.mean(sims >= u_pa))
        p_rao_om = float(np.mean(sims >= u_om))
        c4_pa_ali = float(np.mean(np.cos(4.0 * np.deg2rad(pa_maj))))
        c4_om_ali = float(np.mean(np.cos(4.0 * np.deg2rad(Om))))

        out[name] = dict(
            N_bound=len(bound),
            PA_maj_Rao_U=round(u_pa, 2), PA_maj_Rao_p=round(p_rao_pa, 4),
            PA_maj_m4_p=round(r4_pa["p"], 4), PA_maj_m4_phase=round(r4_pa["phase_deg"], 1),
            PA_maj_cos4_Ali=round(c4_pa_ali, 4),
            Omega_Rao_U=round(u_om, 2), Omega_Rao_p=round(p_rao_om, 4),
            Omega_m4_p=round(r4_om["p"], 4), Omega_m4_phase=round(r4_om["phase_deg"], 1),
            Omega_m4_sin2i_p=round(r4_om_w["p"], 4),
            Omega_cos4_Ali=round(c4_om_ali, 4),
        )
        print(f"  {name:26s} (N={len(bound):2d}): PA_maj [Rao p={p_rao_pa:.4f}, m4 p={r4_pa['p']:.4f} ph={r4_pa['phase_deg']:4.1f}] | Omega [Rao p={p_rao_om:.4f}, m4 p={r4_om['p']:.4f} ph={r4_om['phase_deg']:4.1f}, sin2i m4 p={r4_om_w['p']:.4f}]")
    return out


def run_diag_C_zsign_and_outer_selection(g17, cons, rng):
    """
    1. Autopsy every z_sign degenerate star in Gillessen+2017: compare published
       branch (i, e, |cos i|) vs exact z -> -z mirror branch (i_mir, e_mir, |cos i|_mir)!
    2. Matched-(a_k, e_k) geometric FOV selection check for the 14 outer (a >= 0.5'')
       stars in Consensus2022: given each star's actual (a, e) and observed projected
       radius R_obs(2008), what <|cos i|> does an isotropic distribution predict?
    """
    print("\n=== DIAGNOSTIC C: EXACT z_sign BRANCH AUTOPSY & MATCHED-(a,e) OUTER SELECTION ===")
    z_rows = []
    n_pub_more_edge = 0
    for r in g17:
        if int(r["is_cwd"]) == 1 or r["degeneracy"] != "z_sign":
            continue
        rv, vv = og.state_vector_at_epoch(r["a_as"], r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"], r["tp_yr"], 2008.0)
        r_proj = float(np.hypot(rv[0], rv[1]))
        r_3d = float(np.linalg.norm(rv))
        L_pub = np.cross(rv, vv)
        L_pub_hat = L_pub / np.linalg.norm(L_pub)
        # Mirror state (x, y, -z, vx, vy, vz)
        rm = np.array([rv[0], rv[1], -rv[2]])
        L_mir = np.cross(rm, vv)
        L_mir_hat = L_mir / np.linalg.norm(L_mir)
        # Eccentricity of mirror orbit: e_mir = sqrt(1 + 2 E |L_mir|^2 / GM^2)
        E_spec = 0.5 * float(np.dot(vv, vv)) - og.GM_AS3_YR2 / r_3d
        e_mir = math.sqrt(max(0.0, 1.0 + 2.0 * E_spec * float(np.dot(L_mir, L_mir)) / (og.GM_AS3_YR2**2)))
        i_mir = math.degrees(math.acos(np.clip(L_mir_hat[2], -1.0, 1.0)))
        ci_pub = abs(float(L_pub_hat[2]))
        ci_mir = abs(float(L_mir_hat[2]))
        if ci_pub < ci_mir:
            n_pub_more_edge += 1
        z_rows.append(dict(
            star=r["star"], sp=r["sp_type"], a_as=round(r["a_as"], 2),
            R_proj_2008_as=round(r_proj, 3), r_3d_2008_as=round(r_3d, 3),
            e_pub=round(r["e"], 3), e_mir=round(e_mir, 3),
            i_pub=round(r["i_deg"], 1), i_mir=round(i_mir, 1),
            abs_ci_pub=round(ci_pub, 3), abs_ci_mir=round(ci_mir, 3),
            pub_more_edge=bool(ci_pub < ci_mir),
        ))
        print(f"  {r['star']:5s} ({r['sp_type']}) a={r['a_as']:5.2f}'' R2008={r_proj:.2f}'' r3D={r_3d:.2f}'': pub (i={r['i_deg']:5.1f}, |ci|={ci_pub:.3f}, e={r['e']:.2f}) vs mir (i={i_mir:5.1f}, |ci|={ci_mir:.3f}, e={e_mir:.2f}) {'[PUB MORE EDGE-ON]' if ci_pub < ci_mir else '[MIR MORE EDGE-ON]'}")

    p_binom_edge = float(stats.binomtest(n_pub_more_edge, len(z_rows), 0.5, alternative="greater").pvalue)
    print(f"  => {n_pub_more_edge}/{len(z_rows)} z_sign stars in G17 have the published branch MORE EDGE-ON (lower e) than the exact z-mirror! (1-sided binomial p={p_binom_edge:.4f})")

    # Epoch sensitivity of z_sign branch preference across t_ref in [2002, 2005, 2008, 2011, 2014]
    z_epoch_sens = {}
    for t_check in [2002.0, 2005.0, 2008.0, 2011.0, 2014.0]:
        n_edge_t = 0
        n_nontriv_t = 0
        n_tot_t = 0
        for r in g17:
            if int(r["is_cwd"]) == 1 or r["degeneracy"] != "z_sign":
                continue
            rv_t, vv_t = og.state_vector_at_epoch(r["a_as"], r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"], r["tp_yr"], t_check)
            rm_t = np.array([rv_t[0], rv_t[1], -rv_t[2]])
            Lp_t = np.cross(rv_t, vv_t); Lp_t /= np.linalg.norm(Lp_t)
            Lm_t = np.cross(rm_t, vv_t); Lm_t /= np.linalg.norm(Lm_t)
            n_tot_t += 1
            if abs(float(Lp_t[2])) < abs(float(Lm_t[2])):
                n_edge_t += 1
            if abs(abs(float(Lp_t[2])) - abs(float(Lm_t[2]))) > 0.01:
                n_nontriv_t += 1
        p_all_t = float(stats.binomtest(n_edge_t, n_tot_t, 0.5, alternative="greater").pvalue)
        p_nt_t = float(stats.binomtest(min(n_edge_t, n_nontriv_t), n_nontriv_t, 0.5, alternative="greater").pvalue)
        z_epoch_sens[str(int(t_check))] = dict(
            n_pub_more_edge=n_edge_t, n_total=n_tot_t, p_binom_all=round(p_all_t, 4),
            n_nontriv=n_nontriv_t, p_binom_nontriv=round(p_nt_t, 4),
        )
    print(f"  => z_sign epoch sensitivity (2002-2014): " +
          ", ".join(f"{yr}:{d['n_pub_more_edge']}/{d['n_total']}(p={d['p_binom_all']:.4f})" for yr, d in z_epoch_sens.items()))

    # Matched-(a, e) geometric FOV (+ acceleration SNR) test for the 13 bound outer stars (a >= 0.5'') in Consensus2022
    outer = [r for r in cons if int(r["is_cwd"]) == 0 and r["a_as"] >= 0.5 and r["e"] < 1.0]
    outer_info = []
    # Compute each star's exact projected radius at t = 2008.0 and its min over 1995-2015
    ts = np.linspace(1995.0, 2015.0, 21)
    r_2008_list = []
    for r in outer:
        rv08, _ = og.state_vector_at_epoch(r["a_as"], r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"], r["tp_yr"], 2008.0)
        r08 = float(math.hypot(rv08[0], rv08[1]))
        rs = [og.state_vector_at_epoch(r["a_as"], r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"], r["tp_yr"], t)[0] for t in ts]
        rp = [math.hypot(v[0], v[1]) for v in rs]
        r_2008_list.append(r08)
        outer_info.append(dict(
            star=r["star"], sp=r["sp_type"], a_as=round(r["a_as"], 2), e=round(r["e"], 2),
            i_deg=round(r["i_deg"], 1), abs_ci=round(abs(math.cos(math.radians(r["i_deg"]))), 3),
            R_proj_2008=round(r08, 2), R_proj_2005=round(rp[10], 2), R_proj_min=round(min(rp), 2),
            degeneracy=r["degeneracy"],
        ))
    print(f"\n  Outer bound non-CWD stars (a >= 0.5'', N={len(outer)}): median R_proj(2008) = {np.median(r_2008_list):.2f}'', max R_proj(2008) = {np.max(r_2008_list):.2f}''")
    for oi in outer_info:
        print(f"    {oi['star']:5s} ({oi['sp']}) a={oi['a_as']:4.2f}'' e={oi['e']:.2f} i={oi['i_deg']:5.1f} |ci|={oi['abs_ci']:.3f} R_2008={oi['R_proj_2008']:.2f}'' R_min={oi['R_proj_min']:.2f}'' [{oi['degeneracy']}]")

    # Simulate isotropic orbits with EXACT matched (a_k, e_k) of these 13 outer stars,
    # BOTH pure-FOV AND FOV + 20-yr quadratic acceleration SNR >= 8 (matching Module 5)!
    T_obs, n_ep = 20.0, 21
    ts_rel = np.linspace(-0.5 * T_obs, 0.5 * T_obs, n_ep)
    u_t = 0.5 * (ts_rel**2 - np.mean(ts_rel**2))
    w_acc = u_t / np.sum(u_t**2)
    w_acc_norm = math.sqrt(float(np.sum(w_acc**2)))

    matched_sel = {}
    configs = [
        ("R_FOV=0.6'' (FOV only)", False, 0.6, None, 0.5),
        ("R_FOV=0.8'' (FOV only)", False, 0.8, None, 0.5),
        ("R_FOV=1.0'' (FOV only)", False, 1.0, None, 0.5),
        ("R_proj <= R_2008 (FOV only)", True, None, None, 0.5),
        ("R_FOV=0.6'' + SNR>=8 (0.5mas)", False, 0.6, 8.0, 0.5),
        ("R_FOV=0.8'' + SNR>=8 (0.5mas)", False, 0.8, 8.0, 0.5),
        ("R_FOV=1.0'' + SNR>=8 (0.5mas)", False, 1.0, 8.0, 0.5),
        ("R_proj <= R_2008 + SNR>=8 (0.5mas)", True, None, 8.0, 0.5),
        ("R_proj <= R_2008 + SNR>=8 (0.3mas)", True, None, 8.0, 0.3),
        ("R_proj <= R_2008 + SNR>=8 (1.0mas)", True, None, 8.0, 1.0),
    ]
    obs_mean_13 = float(np.mean([oi["abs_ci"] for oi in outer_info]))
    for cfg_label, use_per_star, r_cut, snr_min, sig_mas in configs:
        n_ens = 5000
        ens_ci = np.empty((n_ens, len(outer)), dtype=float)
        sig_acc = (sig_mas * 1e-3) * w_acc_norm
        for j, r in enumerate(outer):
            a_val = r["a_as"]; e_val = r["e"]
            rc = r_2008_list[j] if use_per_star else r_cut
            n_mean = math.sqrt(og.GM_AS3_YR2 / (a_val**3))
            fac_e = math.sqrt(1.0 - e_val**2)
            collected = []
            while sum(len(c) for c in collected) < n_ens:
                m = 30000
                ci = rng.uniform(-1.0, 1.0, m)
                Om = rng.uniform(0.0, 2.0 * np.pi, m)
                om = rng.uniform(0.0, 2.0 * np.pi, m)
                M0 = rng.uniform(0.0, 2.0 * np.pi, m)
                cO, sO, co, so = np.cos(Om), np.sin(Om), np.cos(om), np.sin(om)
                Px = cO * co - sO * so * ci
                Py = sO * co + cO * so * ci
                Qx = -cO * so - sO * co * ci
                Qy = -sO * so + cO * co * ci
                # First filter by mid-epoch projected FOV (fast!)
                E0 = og.solve_kepler_vec(M0, np.full(m, e_val), n_iter=6)
                cE0 = np.cos(E0) - e_val
                sE0 = fac_e * np.sin(E0)
                x0 = a_val * (cE0 * Px + sE0 * Qx)
                y0 = a_val * (cE0 * Py + sE0 * Qy)
                rp0 = np.hypot(x0, y0)
                in_fov = rp0 <= rc
                if snr_min is None:
                    keep = np.abs(ci[in_fov])
                else:
                    idx = np.nonzero(in_fov)[0]
                    if len(idx) == 0:
                        keep = np.empty(0, dtype=float)
                    else:
                        M_t = M0[idx, None] + n_mean * ts_rel[None, :]
                        E_t = og.solve_kepler_vec(M_t, np.full_like(M_t, e_val), n_iter=5)
                        cEt = np.cos(E_t) - e_val
                        sEt = fac_e * np.sin(E_t)
                        xt = a_val * (cEt * Px[idx, None] + sEt * Qx[idx, None])
                        yt = a_val * (cEt * Py[idx, None] + sEt * Qy[idx, None])
                        ax = xt @ w_acc
                        ay = yt @ w_acc
                        snr = np.hypot(ax, ay) / sig_acc
                        r_max = np.max(np.hypot(xt, yt), axis=1)
                        keep = np.abs(ci[idx[(snr >= snr_min) & (r_max > 0.02)]])
                if len(keep) > 0:
                    collected.append(keep)
            ens_ci[:, j] = np.concatenate(collected)[:n_ens]
        sim_means_13 = np.mean(ens_ci, axis=1)
        p_edge = float(np.mean(sim_means_13 <= obs_mean_13))
        matched_sel[cfg_label] = dict(
            obs_mean_13=round(obs_mean_13, 3),
            pred_mean_13=round(float(np.mean(sim_means_13)), 3),
            p_edge_1s=round(p_edge, 4),
        )
        print(f"  Matched-(a,e) [{cfg_label:35s}]: obs <|ci|>={obs_mean_13:.3f} vs pred={np.mean(sim_means_13):.3f} (p_edge={p_edge:.4f})")

    return dict(
        z_sign_stars=z_rows,
        n_pub_more_edge_on=n_pub_more_edge,
        n_z_sign_total=len(z_rows),
        p_binom_pub_more_edge=round(p_binom_edge, 4),
        z_sign_epoch_sensitivity=z_epoch_sens,
        outer_bound_stars=outer_info,
        matched_ae_selection=matched_sel,
    )


def run_diag_D_dusty_girdle(p24, rng):
    """
    Decompose Peissker+2024's 13 dusty objects into oblate girdle (edge-on) vs
    prolate single-plane clustering (Woodcock shape parameter K = ln(l3/l2)/ln(l2/l1))
    and inspect individual Omega / separation from Ali Red plane.
    """
    print("\n=== DIAGNOSTIC D: PEISSKER+2024 13 DUSTY OBJECTS — GIRDLE VS SINGLE-PLANE ===")
    L = extract_normals(p24)
    N = len(p24)
    T = (L.T @ L) / N
    evals, evecs = np.linalg.eigh(T)  # ascending l1 <= l2 <= l3
    l1, l2, l3 = float(evals[0]), float(evals[1]), float(evals[2])
    woodcock_K = math.log(l3 / l2) / math.log(l2 / l1)  # K < 1: oblate girdle; K > 1: prolate cluster
    # Minimum eigenvector (normal to the girdle plane of orbit normals):
    e_min = evecs[:, 0]
    if e_min[2] < 0:
        e_min = -e_min
    ang_girdle_to_los = float(np.rad2deg(np.arccos(min(1.0, abs(float(e_min[2]))))))

    # Check Omega_mod180 distribution of the 13 dusty objects!
    Om = np.array([r["Omega_deg"] for r in p24])
    inc = np.array([r["i_deg"] for r in p24])
    r2_om = og.rayleigh_m(Om, m=2)
    r2_om_w = og.rayleigh_m(Om, m=2, weights=np.sin(np.deg2rad(inc))**2)
    # Single-axis alignment with Red disk (Om=90 -> cos(2*(Om-90)) = -cos(2*Om))
    c2_red = float(np.mean(np.cos(2.0 * np.deg2rad(Om - 90.0))))
    z_c2_red = c2_red * math.sqrt(2.0 * N)
    p_c2_red = float(1.0 - stats.norm.cdf(z_c2_red))

    # Compare PA_pub_deg vs Thiele-Innes PA_maj (East-of-North) AND West-of-North mirrored (180-PA_TI, 180-Omega)
    per_obj = []
    u_red = og.edge_on_plane_normal(90.0)
    def ax_diff(a, b):
        d = abs((a - b) % 180.0)
        return min(d, 180.0 - d)
    diffs_eon, diffs_won_ti, diffs_won_om = [], [], []
    for r, Lv in zip(p24, L):
        pm = og.projected_ellipse_pa_deg(r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"])
        pa_p = r["PA_pub_deg"] % 180.0
        d_eon = ax_diff(pa_p, pm)
        d_won_ti = ax_diff(pa_p, (180.0 - pm) % 180.0)
        d_won_om = ax_diff(pa_p, (180.0 - r["Omega_deg"]) % 180.0)
        diffs_eon.append(d_eon); diffs_won_ti.append(d_won_ti); diffs_won_om.append(d_won_om)
        sep_red = float(np.rad2deg(np.arccos(min(1.0, abs(float(np.dot(Lv, u_red)))))))
        per_obj.append(dict(
            star=r["star"], a_as=round(r["a_as"], 2), i_deg=round(r["i_deg"], 1),
            Om_mod180=round(r["Omega_deg"] % 180.0, 1), PA_pub_mod180=round(pa_p, 1),
            PA_TI_maj=round(pm, 1), PA_TI_WoN=round((180.0 - pm) % 180.0, 1),
            diff_EoN_deg=round(d_eon, 1), diff_WoN_TI_deg=round(d_won_ti, 1), diff_WoN_Om_deg=round(d_won_om, 1),
            sep_from_Red_normal_deg=round(sep_red, 1),
        ))
        print(f"  {r['star']:7s} a={r['a_as']:5.2f}'' i={r['i_deg']:5.1f} Om%180={r['Omega_deg']%180:5.1f} PA_pub={pa_p:5.1f} PA_TI={pm:5.1f} (180-TI={(180-pm)%180:5.1f}) dEoN={d_eon:4.1f} dWoN={d_won_ti:4.1f} sep_Red3D={sep_red:5.1f}")

    print(f"  Median PA_pub discrepancy: EoN |PA-PA_TI| = {np.median(diffs_eon):.1f} deg; WoN |PA-(180-PA_TI)| = {np.median(diffs_won_ti):.1f} deg; WoN |PA-(180-Om)| = {np.median(diffs_won_om):.1f} deg")
    print(f"  Eigenvalues: [{l1:.3f}, {l2:.3f}, {l3:.3f}] -> Woodcock K = {woodcock_K:.2f} (<1 = oblate edge-on girdle, >1 = prolate single plane)")
    print(f"  Smallest eigenvector (deficit axis) angle from Line-of-Sight: {ang_girdle_to_los:.1f} deg")
    print(f"  Dusty Omega Rayleigh m=2 (single edge-on plane): R={r2_om['R']:.3f}, p={r2_om['p']:.4f}, phase={r2_om['phase_deg']:.1f} deg (sin^2i weighted p={r2_om_w['p']:.4f})")
    print(f"  Dusty signed alignment with Red (Om=90): <cos 2(Om-90)> = {c2_red:+.3f} (z={z_c2_red:+.2f}, 1-sided p={p_c2_red:.4f})")

    return dict(
        evals=[round(l1, 4), round(l2, 4), round(l3, 4)],
        woodcock_K=round(woodcock_K, 3),
        deficit_axis_angle_from_LOS_deg=round(ang_girdle_to_los, 1),
        omega_m2_R=round(r2_om["R"], 3), omega_m2_p=round(r2_om["p"], 4), omega_m2_phase_deg=round(r2_om["phase_deg"], 1),
        omega_m2_sin2i_p=round(r2_om_w["p"], 4),
        signed_cos2_red=round(c2_red, 3), z_cos2_red=round(z_c2_red, 2), p_1s_cos2_red=round(p_c2_red, 4),
        median_PA_diff_EoN_deg=round(float(np.median(diffs_eon)), 1),
        median_PA_diff_WoN_TI_deg=round(float(np.median(diffs_won_ti)), 1),
        median_PA_diff_WoN_Om_deg=round(float(np.median(diffs_won_om)), 1),
        objects=per_obj,
    )


def run_diag_E_ha_bug_and_m4_conv(cons, rng):
    """
    1. Exact proof/reproduction of the Berens (2009)/Zar (1999) single-term
       Hodges-Ajne approximation failure at m = n/2 (antipodal data, n=78).
    2. Calibration convergence table for Module 4 f_95 upper limit on
       Consensus22_noCWD8 (N=33) at RMS=20 deg across n_cal = 500, 2000, 6000.
    """
    print("\n=== DIAGNOSTIC E: HODGES-AJNE SINGLE-TERM BUG & MODULE 4 CONVERGENCE ===")
    n = 78
    ha_rows = []
    for m in [20, 25, 30, 35, 37, 38, 39]:
        if 2 * m == n:
            single, full = 0.0, 1.0
            A_val = None
        else:
            A = math.pi * math.sqrt(n) / (2.0 * (n - 2 * m))
            A_val = round(A, 3)
            single = math.sqrt(2.0 * math.pi) / A * math.exp(-math.pi**2 / (8.0 * A**2))
            full = math.sqrt(2.0 * math.pi) / A * sum(
                math.exp(-((2 * k + 1) ** 2) * math.pi**2 / (8.0 * A**2)) for k in range(200)
            )
        ha_rows.append(dict(m=m, n_minus_2m=n - 2 * m, A=A_val, p_single_term=round(single, 6), p_full_series=round(full, 6)))
    print(f"  Hodges-Ajne n=78 at m=39 (antipodal): single-term={ha_rows[-1]['p_single_term']}, exact={ha_rows[-1]['p_full_series']}")

    # Module 4 convergence check: f_90 and f_95 at RMS=20 deg for Consensus22_noCWD8 (N=33)
    rows33 = [r for r in cons if int(r["is_cwd"]) == 0]
    L33 = extract_normals(rows33)
    N = len(rows33)
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    kap = og.kappa_for_rms_angle_deg(20.0)
    M_k = float(og.watson_M(kap))
    d1_obs = np.exp(kap * (L33 @ u_black) ** 2) / M_k
    d2_obs = np.exp(kap * (L33 @ u_red) ** 2) / M_k
    dmix_obs = 0.5 * (d1_obs + d2_obs)
    f_fine = np.linspace(0.0, 1.0, 41)
    ll_obs = np.array([float(np.sum(np.log((1.0 - f) + f * dmix_obs))) for f in f_fine])
    fhat = float(f_fine[int(np.argmax(ll_obs))])
    q_obs_arr = 2.0 * (np.max(ll_obs) - ll_obs)

    f_cal_grid = np.linspace(0.0, 1.0, 21)
    # Run max n_cal = 6000 and slice nested prefixes 500, 2000, 6000
    n_max = 6000
    p_by_ncal = {nc: [] for nc in (500, 2000, 6000)}
    for idx_fc, f_true in enumerate(f_cal_grid):
        idx_fg = idx_fc * 2
        n_tot = n_max * N
        is_p = rng.uniform(0.0, 1.0, size=n_tot) < f_true
        n_p = int(np.sum(is_p))
        Ls = np.empty((n_tot, 3), dtype=float)
        if n_tot - n_p > 0:
            Ls[~is_p] = og.sample_isotropic_normals(rng, 1, n_tot - n_p)[0]
        if n_p > 0:
            w1 = rng.uniform(0.0, 1.0, size=n_p) < 0.5
            n1 = int(np.sum(w1)); n2 = n_p - n1
            Lp = np.empty((n_p, 3), dtype=float)
            if n1 > 0:
                Lp[w1] = og.sample_watson_axis(rng, u_black, kap, n1)
            if n2 > 0:
                Lp[~w1] = og.sample_watson_axis(rng, u_red, kap, n2)
            Ls[is_p] = Lp
        Ls = Ls.reshape(n_max, N, 3)
        dmix = 0.5 * (np.exp(kap * (Ls[:, :, 1] ** 2)) + np.exp(kap * (Ls[:, :, 0] ** 2))) / M_k
        ll_true = np.sum(np.log((1.0 - f_true) + f_true * dmix), axis=1)
        f_hat_s, ll_max = og._solve_1d_mix_batch(np.ones_like(dmix), dmix, n_bisect=28)
        ll_max = np.maximum(0.0, ll_max)
        q_sim = np.where(f_hat_s > f_true, 0.0, np.maximum(0.0, 2.0 * (ll_max - ll_true)))
        q_obs = 0.0 if fhat > f_true else float(q_obs_arr[idx_fg])
        for nc in (500, 2000, 6000):
            p_by_ncal[nc].append(float(np.mean(q_sim[:nc] >= q_obs)))

    def interp_ul(p_arr, alpha):
        for k in range(len(f_cal_grid) - 1):
            if f_cal_grid[k] >= fhat and p_arr[k] >= alpha and p_arr[k + 1] < alpha:
                frac = (p_arr[k] - alpha) / max(1e-12, p_arr[k] - p_arr[k + 1])
                return float(f_cal_grid[k] + frac * (f_cal_grid[k + 1] - f_cal_grid[k]))
        return 1.0

    m4_conv = {}
    for nc in (500, 2000, 6000):
        m4_conv[str(nc)] = dict(
            f90=round(interp_ul(p_by_ncal[nc], 0.10), 4),
            f95=round(interp_ul(p_by_ncal[nc], 0.05), 4),
        )
    print(f"  Module 4 convergence (Consensus22_noCWD8, RMS=20 deg): {m4_conv}")
    return dict(hodges_ajne_bug_table=ha_rows, module4_ncal_convergence=m4_conv)


def run_diag_F_s301_and_tilted_pole(cons, rng):
    """
    1. Robustness check adding GRAVITY+2026 (arXiv:2607.12664, Extended Data Table 2)
       short-period star S301 (both no-RV mirror solutions) to Consensus22_noCWD8 (N=34).
    2. Check Ali+2020 Fig. 8b/f 25-degree tilted-pole two-plane geometry on Consensus22_noCWD8.
    """
    print("\n=== DIAGNOSTIC F: GRAVITY+2026 S301 & ALI+2020 25-DEG TILTED POLE CHECK ===")
    rows33 = [r for r in cons if int(r["is_cwd"]) == 0]
    L33 = extract_normals(rows33)
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)

    # S301 two solutions from GRAVITY+2026 (2607.12664 Extended Data Table 2)
    s301_branches = {
        "sol1_i124.09_Om73.8": og.orbit_normals([124.09], [73.8])[0],
        "sol2_i122.84_Om256.9": og.orbit_normals([122.84], [256.9])[0],
    }
    Lb34 = og.sample_isotropic_normals(rng, 20000, 34)
    null34 = og.two_watson_lrt_batch(Lb34, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
    s301_out = {}
    for bname, L_s in s301_branches.items():
        L34 = np.vstack([L33, L_s[None, :]])
        res_eq = og.two_watson_loglik_ratio(L34, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
        p_eq = float(np.mean(null34 >= res_eq["lrt"]))
        mean_ci = float(np.mean(np.abs(L34[:, 2])))
        s301_out[bname] = dict(N=34, lrt_AliEq=round(res_eq["lrt"], 3), p_AliEq=round(p_eq, 4), mean_abs_ci=round(mean_ci, 4))
        print(f"  Consensus22_noCWD8 + S301 ({bname}): LRT_AliEq={res_eq['lrt']:.3f}, p={p_eq:.4f}, <|cos i|>={mean_ci:.4f}")

    # Ali+2020 25-degree tilted-pole check: rotate (u_black, u_red) by 25 deg around sky axis at azimuth phi
    tilt = math.radians(25.0)
    ct, st = math.cos(tilt), math.sin(tilt)
    best_tilt = dict(lrt=-1.0, phi_deg=0.0)
    for phi_deg in np.linspace(0.0, 355.0, 72):
        # Rodrigues rotation of u_black=(0,-1,0) and u_red=(1,0,0) by 25 deg around k=(cos phi, sin phi, 0)
        ph = math.radians(phi_deg)
        k = np.array([math.cos(ph), math.sin(ph), 0.0])
        def rot(v):
            return v * ct + np.cross(k, v) * st + k * np.dot(k, v) * (1.0 - ct)
        u1 = rot(u_black)
        u2 = rot(u_red)
        r = og.two_watson_loglik_ratio(L33, u1, u2, KAPPA_GRID, w_fixed=0.5)
        if r["lrt"] > best_tilt["lrt"]:
            best_tilt = dict(lrt=r["lrt"], phi_deg=float(phi_deg), f_hat=r["f_hat"], kappa_hat=r["kappa_hat"])
    Lb33 = og.sample_isotropic_normals(rng, 20000, 33)
    null33 = og.two_watson_lrt_batch(Lb33, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
    p_uncorr = float(np.mean(null33 >= best_tilt["lrt"]))
    tilt_out = dict(
        max_lrt_25deg=round(best_tilt["lrt"], 3),
        best_phi_deg=round(best_tilt["phi_deg"], 1),
        p_uncorrected_single_axis=round(p_uncorr, 4),
    )
    print(f"  Ali+2020 25-deg tilted-pole scan on Consensus22_noCWD8: max LRT={best_tilt['lrt']:.3f} (at phi={best_tilt['phi_deg']:.1f} deg), uncorrected p={p_uncorr:.4f}")
    return dict(s301_check=s301_out, tilted_25deg_pole=tilt_out)


def run_diag_G_bayes_factors_and_robustness(g17, ali, cons, p_short, rng):
    """
    Exact Bayesian model comparison (2D quadrature Bayes factors B_10 under both
    pure isotropy and selection-filtered background density g_sel(|cos i|), with
    quadrature convergence check), continuous-kappa & 1-deg Phi_0 resolution check,
    and leave-one-out (LOO) leverage analysis across Ali20, G17, Consensus22, and +PShort.
    """
    print("\n=== DIAGNOSTIC G: SELECTION-AWARE BAYES FACTORS B_10, CONTINUOUS-KAPPA & LOO ===")
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    pa_gp, _ = og.galactic_plane_pa_deg()
    u_gp1 = og.edge_on_plane_normal((pa_gp - 45.0) % 180.0)
    u_gp2 = og.edge_on_plane_normal((pa_gp + 45.0) % 180.0)

    g17_sp = {r["star"]: r["sp_type"] for r in g17}
    ali_ncwd = [dict(r, sp_type=g17_sp.get(r["star"], "u")) for r in ali if int(r["is_cwd"]) == 0]
    g17_ncwd = [r for r in g17 if int(r["is_cwd"]) == 0]
    cons_ncwd = [r for r in cons if int(r["is_cwd"]) == 0]
    cons_plus = [r for r in (cons + p_short) if int(r["is_cwd"]) == 0]

    # Build smooth reflected selection densities g_early(|cos i|), g_late(|cos i|) from 200k orbits
    se = ra.simulate_selection(rng, 200000, gamma=2.8, R_fov_as=1.0, snr_acc_min=8.0)["abs_ci_sample"]
    sl = ra.simulate_selection(rng, 200000, gamma=1.2, R_fov_as=1.0, snr_acc_min=8.0)["abs_ci_sample"]

    def make_density(pool, n_bins=50):
        edges = np.linspace(0.0, 1.0, n_bins + 1)
        h, _ = np.histogram(pool, bins=edges, density=True)
        for _ in range(3):
            hp = np.concatenate([[h[0]], h, [h[-1]]])
            h = 0.25 * hp[:-2] + 0.5 * hp[1:-1] + 0.25 * hp[2:]
        h /= np.mean(h)
        centers = 0.5 * (edges[:-1] + edges[1:])
        return lambda u: np.interp(np.clip(u, 0.0, 1.0), centers, h)

    g_e = make_density(se)
    g_l = make_density(sl)
    z_q = np.linspace(0.005, 0.995, 100)
    ge_q, gl_q = g_e(z_q), g_l(z_q)

    def calc_bf10(rows, u1, u2, use_sel=True, mod_plane=False, nf=40, nr=25):
        L = extract_normals(rows)
        abs_ci = np.abs(L[:, 2])
        g_bg = np.array([float(g_l(u)) if r["sp_type"] == "l" else float(g_e(u)) for r, u in zip(rows, abs_ci)]) if use_sel else np.ones(len(rows))
        c1s, c2s = (L @ u1) ** 2, (L @ u2) ** 2
        f_pts = (np.arange(nf) + 0.5) / nf
        rms_pts = 10.0 + 20.0 * (np.arange(nr) + 0.5) / nr
        log_terms = []
        for rms in rms_pts:
            kap = og.kappa_for_rms_angle_deg(rms)
            Mk = float(og.watson_M(kap))
            w_raw = 0.5 * (np.exp(kap * c1s) + np.exp(kap * c2s)) / Mk
            if mod_plane and use_sel:
                arg = 0.5 * kap * (1.0 - z_q**2)
                w_z = np.exp(arg) * special.i0(arg) / Mk
                Ze, Zl = float(np.mean(ge_q * w_z)), float(np.mean(gl_q * w_z))
                Z_arr = np.array([Zl if r["sp_type"] == "l" else Ze for r in rows])
                d_plane = (g_bg * w_raw) / Z_arr
            else:
                d_plane = w_raw
            ratio = d_plane / g_bg
            for f in f_pts:
                log_terms.append(float(np.sum(np.log((1.0 - f) + f * ratio))))
        lt = np.array(log_terms)
        m = float(np.max(lt))
        return float(np.exp(m) * np.mean(np.exp(lt - m)))

    bf_out = {}
    for sn, rows in [("Ali20_noCWD7", ali_ncwd), ("G17_noCWD8", g17_ncwd),
                     ("Consensus22_noCWD8", cons_ncwd), ("Consensus22+PShort_noCWD", cons_plus)]:
        bf_out[sn] = dict(
            B10_iso_090=round(calc_bf10(rows, u_black, u_red, use_sel=False), 2),
            B10_sel_090=round(calc_bf10(rows, u_black, u_red, use_sel=True, mod_plane=False), 2),
            B10_selmod_090=round(calc_bf10(rows, u_black, u_red, use_sel=True, mod_plane=True), 2),
            B10_iso_gp45=round(calc_bf10(rows, u_gp1, u_gp2, use_sel=False), 2),
            B10_sel_gp45=round(calc_bf10(rows, u_gp1, u_gp2, use_sel=True, mod_plane=False), 2),
            B10_selmod_gp45=round(calc_bf10(rows, u_gp1, u_gp2, use_sel=True, mod_plane=True), 2),
        )
        b = bf_out[sn]
        print(f"  {sn:24s}: 0/90 B10(iso/sel/selmod)={b['B10_iso_090']:.2f}/{b['B10_sel_090']:.2f}/{b['B10_selmod_090']:.2f} | GP45 B10={b['B10_iso_gp45']:.2f}/{b['B10_sel_gp45']:.2f}/{b['B10_selmod_gp45']:.2f}")

    # Quadrature convergence check on Consensus22_noCWD8
    bf_conv = {
        f"{nf}x{nr}": dict(
            B10_sel_090=round(calc_bf10(cons_ncwd, u_black, u_red, True, False, nf, nr), 4),
            B10_sel_gp45=round(calc_bf10(cons_ncwd, u_gp1, u_gp2, True, False, nf, nr), 4),
        )
        for nf, nr in [(20, 15), (40, 25), (80, 50)]
    }

    # Continuous-kappa maximization (multi-bracket to guarantee global optimum) & 1-deg Phi_0 peak + LOO
    cont_and_loo = {}
    for sn, rows in [("Ali20_noCWD7", ali_ncwd), ("G17_noCWD8", g17_ncwd), ("Consensus22_noCWD8", cons_ncwd)]:
        L = extract_normals(rows)
        def cont_max(u1, u2):
            best_v, best_k = 0.0, 1.0
            for lo, hi in [(0.5, 3.0), (2.5, 8.0), (7.0, 20.0), (18.0, 50.0)]:
                r_opt = optimize.minimize_scalar(lambda k: -og.two_watson_loglik_ratio(L, u1, u2, [k], w_fixed=0.5)["lrt"], bounds=(lo, hi), method="bounded")
                if -r_opt.fun > best_v:
                    best_v, best_k = float(-r_opt.fun), float(r_opt.x)
            return round(best_v, 3), round(best_k, 2)

        ga = og.two_watson_loglik_ratio(L, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
        gg = og.two_watson_loglik_ratio(L, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
        ca, ka = cont_max(u_black, u_red)
        cg, kg = cont_max(u_gp1, u_gp2)

        phis = np.arange(0.0, 90.0, 1.0)
        vals = [og.two_watson_loglik_ratio(L, og.edge_on_plane_normal(p), og.edge_on_plane_normal(p + 90.0), KAPPA_GRID, w_fixed=0.5)["lrt"] for p in phis]
        ib = int(np.argmax(vals))

        # Leave-one-out top-5 drops
        da, dg = [], []
        for k, r in enumerate(rows):
            Lk = np.delete(L, k, axis=0)
            la = og.two_watson_loglik_ratio(Lk, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
            lg = og.two_watson_loglik_ratio(Lk, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
            da.append((round(ga - la, 2), r["star"], round(la, 2)))
            dg.append((round(gg - lg, 2), r["star"], round(lg, 2)))
        da.sort(reverse=True); dg.sort(reverse=True)

        cont_and_loo[sn] = dict(
            lrt_090_grid=round(ga, 3), lrt_090_cont=ca, kappa_090_cont=ka,
            lrt_gp45_grid=round(gg, 3), lrt_gp45_cont=cg, kappa_gp45_cont=kg,
            phi0_peak_1deg=int(phis[ib]), lrt_peak_1deg=round(float(vals[ib]), 2),
            loo_top5_090=[dict(star=s, drop=d, lrt_without=v) for d, s, v in da[:5]],
            loo_top5_gp45=[dict(star=s, drop=d, lrt_without=v) for d, s, v in dg[:5]],
        )
        print(f"  {sn:20s}: grid vs cont 0/90={ga:.3f}/{ca:.3f} (k={ka}), GP45={gg:.3f}/{cg:.3f} (k={kg}), 1-deg peak={int(phis[ib])} deg (LRT={vals[ib]:.2f})")

    return dict(bayes_factors=bf_out, bf_quadrature_convergence=bf_conv, continuous_kappa_and_loo=cont_and_loo)


def run_diag_H_energy_distance_and_tilted_s301(g17, ali, cons, vf22, p_short, p24, rng):
    """
    1. Strictly characteristic Veronese-Euclidean RP^2 energy-distance omnibus
       goodness-of-fit test E_RP2(X; P_null) using d(x,y) = (1/sqrt(2))||x x^T - y y^T||_F
       = sqrt(1 - (x.y)^2) = sin(angle(x,y)), calibrated against both pure isotropy
       and our baseline selection-filtered isotropic null (R_FOV=1.0'', SNR_acc>=8,
       early gamma=2.8 / late gamma=1.2; n_mc=20,000), plus 2-plane & 3-orthogonal-plane
       power check at N=33.
    2. GRAVITY+2026 S301 (arXiv:2607.12664, both mirror solutions) added to
       Consensus22_noCWD8 (N=34) under baseline selection null at 0/90 and GP+/-45.
    3. Look-elsewhere-corrected Ali+2020 25-deg tilted-pole scan under baseline
       selection null for Ali20_noCWD7, G17_noCWD8, and Consensus22_noCWD8.
    """
    print("\n=== DIAGNOSTIC H: VERONESE-EUCLIDEAN RP^2 ENERGY DISTANCE, SELECTION-NULL S301 & 25-DEG TILT ===")
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    pa_gp, _ = og.galactic_plane_pa_deg()
    u_gp1 = og.edge_on_plane_normal((pa_gp - 45.0) % 180.0)
    u_gp2 = og.edge_on_plane_normal((pa_gp + 45.0) % 180.0)

    g17_sp = {r["star"]: r["sp_type"] for r in g17}
    ali_ncwd = [dict(r, sp_type=g17_sp.get(r["star"], "u")) for r in ali if int(r["is_cwd"]) == 0]
    g17_ncwd = [r for r in g17 if int(r["is_cwd"]) == 0]
    cons_ncwd = [r for r in cons if int(r["is_cwd"]) == 0]
    cons_plus = [r for r in (cons + p_short) if int(r["is_cwd"]) == 0]
    vf22_ncwd = [r for r in vf22 if int(r["is_cwd"]) == 0]

    # Precompute azimuthally averaged Veronese kernel K(u, v) on 100 u-bins x 64 phi-pts
    nb = 100
    u_grid = (np.arange(nb) + 0.5) / nb
    s_grid = np.sqrt(1.0 - u_grid**2)
    phi_q = (np.arange(64) + 0.5) * (math.pi / 64.0)
    cphi = np.cos(phi_q)[None, None, :]
    dots = s_grid[:, None, None] * s_grid[None, :, None] * cphi + (u_grid[:, None] * u_grid[None, :])[:, :, None]
    K_mat = np.mean(np.sqrt(np.maximum(0.0, 1.0 - dots**2)), axis=2)  # (nb, nb)

    # Sanity check against exact isotropic analytic expectation pi/4
    h_iso_check = np.mean(K_mat, axis=1)
    iso_err = float(np.max(np.abs(h_iso_check - math.pi / 4.0)))
    print(f"  Kernel isotropic sanity check: max |h_iso(u) - pi/4| = {iso_err:.6f}")

    # Baseline selection pools (200k simulated orbits each)
    pool_e = ra.simulate_selection(rng, 200000, gamma=2.8, R_fov_as=1.0, snr_acc_min=8.0)["abs_ci_sample"]
    pool_l = ra.simulate_selection(rng, 200000, gamma=1.2, R_fov_as=1.0, snr_acc_min=8.0)["abs_ci_sample"]
    edges = np.linspace(0.0, 1.0, nb + 1)
    we, _ = np.histogram(pool_e, bins=edges); we = we / float(np.sum(we))
    wl, _ = np.histogram(pool_l, bins=edges); wl = wl / float(np.sum(wl))

    def energy_stat_batch(L_batch, h_vec, c_const):
        # L_batch: (B, N, 3)
        z = np.abs(L_batch[:, :, 2])
        h_vals = np.interp(z, u_grid, h_vec)
        term1 = 2.0 * np.mean(h_vals, axis=1)
        G = np.einsum("bik,bjk->bij", L_batch, L_batch)
        D = np.sqrt(np.maximum(0.0, 1.0 - G * G))
        term2 = np.mean(D, axis=(1, 2))
        return term1 - term2 - c_const

    def draw_sel_batch(n_mc, n_e, n_l):
        N = n_e + n_l
        z = np.empty((n_mc, N), dtype=float)
        if n_e > 0:
            z[:, :n_e] = pool_e[rng.integers(0, len(pool_e), size=(n_mc, n_e))]
        if n_l > 0:
            z[:, n_e:] = pool_l[rng.integers(0, len(pool_l), size=(n_mc, n_l))]
        z *= rng.choice([-1.0, 1.0], size=(n_mc, N))
        s = np.sqrt(np.maximum(0.0, 1.0 - z * z))
        om = rng.uniform(0.0, 2.0 * math.pi, size=(n_mc, N))
        return np.stack([s * np.sin(om), -s * np.cos(om), z], axis=-1)

    n_mc_ed = 20000
    h_iso_vec = np.full(nb, math.pi / 4.0)
    c_iso = math.pi / 4.0
    ed_targets = [
        ("Ali20_noCWD7", ali_ncwd, sum(1 for r in ali_ncwd if r["sp_type"] != "l"), sum(1 for r in ali_ncwd if r["sp_type"] == "l")),
        ("G17_noCWD8", g17_ncwd, sum(1 for r in g17_ncwd if r["sp_type"] != "l"), sum(1 for r in g17_ncwd if r["sp_type"] == "l")),
        ("Consensus22_noCWD8", cons_ncwd, sum(1 for r in cons_ncwd if r["sp_type"] != "l"), sum(1 for r in cons_ncwd if r["sp_type"] == "l")),
        ("Consensus22+PShort_noCWD", cons_plus, sum(1 for r in cons_plus if r["sp_type"] != "l"), sum(1 for r in cons_plus if r["sp_type"] == "l")),
        ("vF22_noCWD_young", vf22_ncwd, len(vf22_ncwd), 0),
        ("Peissker24_Dusty_ALL", p24, 0, len(p24)),
    ]

    ed_out = {}
    null_sel_33 = None
    h_sel_33 = None
    c_sel_33 = None
    for name, rows, ne, nl in ed_targets:
        N = ne + nl
        L_obs = extract_normals(rows)[None, :, :]
        w_mix = (ne * we + nl * wl) / float(N)
        h_sel = K_mat @ w_mix
        c_sel = float(w_mix @ h_sel)

        e_iso_obs = float(energy_stat_batch(L_obs, h_iso_vec, c_iso)[0])
        e_sel_obs = float(energy_stat_batch(L_obs, h_sel, c_sel)[0])

        # Compute null distributions in chunks of 4000 for low memory footprint
        null_iso = np.empty(n_mc_ed, dtype=float)
        null_sel = np.empty(n_mc_ed, dtype=float)
        chunk = 4000
        for s0 in range(0, n_mc_ed, chunk):
            s1 = min(n_mc_ed, s0 + chunk)
            Lb_i = og.sample_isotropic_normals(rng, s1 - s0, N)
            Lb_s = draw_sel_batch(s1 - s0, ne, nl)
            null_iso[s0:s1] = energy_stat_batch(Lb_i, h_iso_vec, c_iso)
            null_sel[s0:s1] = energy_stat_batch(Lb_s, h_sel, c_sel)

        p_iso = float(np.mean(null_iso >= e_iso_obs))
        p_sel = float(np.mean(null_sel >= e_sel_obs))
        ed_out[name] = dict(
            N=N, n_early=ne, n_late=nl,
            E_iso=round(e_iso_obs, 4), p_iso=round(p_iso, 4),
            E_sel=round(e_sel_obs, 4), p_sel=round(p_sel, 4),
        )
        print(f"  [Energy RP^2] {name:24s} (N={N:2d}): E_iso={e_iso_obs:.4f} (p={p_iso:.4f}) | E_sel={e_sel_obs:.4f} (p={p_sel:.4f})")
        if name == "Consensus22_noCWD8":
            null_sel_33 = null_sel
            h_sel_33 = h_sel
            c_sel_33 = c_sel

    # Energy-distance power check at N=33 (2-plane and 3-orthogonal-plane, RMS=15 deg)
    crit05 = float(np.quantile(null_sel_33, 0.95))
    crit01 = float(np.quantile(null_sel_33, 0.99))
    kap15 = og.kappa_for_rms_angle_deg(15.0)
    ed_power = {}
    n_pow = 1000
    for label, axes, f_val in [
        ("2plane_f0.5_rms15", [u_black, u_red], 0.5),
        ("2plane_f0.7_rms15", [u_black, u_red], 0.7),
        ("3ortho_f0.8_rms15", [u_black, u_red, np.array([0.0, 0.0, 1.0])], 0.8),
    ]:
        # Background drawn from Consensus22 selection null (25 early, 8 late)
        Lb = draw_sel_batch(n_pow, 25, 8)
        mask = rng.uniform(0.0, 1.0, size=(n_pow, 33)) < f_val
        n_pl = int(np.sum(mask))
        if n_pl > 0:
            ax_idx = rng.integers(0, len(axes), size=n_pl)
            L_pl = np.empty((n_pl, 3), dtype=float)
            for k_ax, u_ax in enumerate(axes):
                m_ax = (ax_idx == k_ax)
                if np.any(m_ax):
                    L_pl[m_ax] = og.sample_watson_axis(rng, u_ax, kap15, int(np.sum(m_ax)))
            Lb[mask] = L_pl
        e_alt = energy_stat_batch(Lb, h_sel_33, c_sel_33)
        ed_power[label] = dict(
            p_lt_005=round(float(np.mean(e_alt >= crit05)), 3),
            p_lt_001=round(float(np.mean(e_alt >= crit01)), 3),
        )
        print(f"  [Energy power N=33] {label:20s}: P(p<0.05)={ed_power[label]['p_lt_005']:.3f}, P(p<0.01)={ed_power[label]['p_lt_001']:.3f}")

    # 2. GRAVITY+2026 S301 under baseline selection null at 0/90 and GP+/-45 (N=34, n_mc=20,000)
    L33 = extract_normals(cons_ncwd)
    s301_branches = {
        "sol1_i124.09_Om73.8": og.orbit_normals([124.09], [73.8])[0],
        "sol2_i122.84_Om256.9": og.orbit_normals([122.84], [256.9])[0],
    }
    # S301 is a faint/early-type S-star: 26 early, 8 late
    Lb34_sel = draw_sel_batch(20000, 26, 8)
    null34_sel = og.two_watson_lrt_batch(Lb34_sel, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
    s301_sel = {}
    for bname, L_s in s301_branches.items():
        L34 = np.vstack([L33, L_s[None, :]])
        l_090 = og.two_watson_loglik_ratio(L34, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
        l_gp = og.two_watson_loglik_ratio(L34, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
        p_090 = float(np.mean(null34_sel >= l_090))
        p_gp = float(np.mean(null34_sel >= l_gp))
        s301_sel[bname] = dict(
            N=34, lrt_090=round(l_090, 3), p_sel_090=round(p_090, 4),
            lrt_gp45=round(l_gp, 3), p_sel_gp45=round(p_gp, 4),
        )
        print(f"  [S301 sel-null] {bname:22s}: 0/90 LRT={l_090:.3f} (p_sel={p_090:.4f}) | GP45 LRT={l_gp:.3f} (p_sel={p_gp:.4f})")

    # 3. Look-elsewhere-corrected 25-deg tilted-pole check under baseline selection null (n_mc=4,000)
    tilt = math.radians(25.0)
    ct, st = math.cos(tilt), math.sin(tilt)
    phi_scan = np.linspace(0.0, 345.0, 24)  # 15-deg azimuth grid (matches 72-pt peak to <0.05)
    tilt_pairs = []
    for ph_deg in phi_scan:
        ph = math.radians(ph_deg)
        k = np.array([math.cos(ph), math.sin(ph), 0.0])
        u1 = u_black * ct + np.cross(k, u_black) * st + k * np.dot(k, u_black) * (1.0 - ct)
        u2 = u_red * ct + np.cross(k, u_red) * st + k * np.dot(k, u_red) * (1.0 - ct)
        tilt_pairs.append((u1, u2))

    def max_tilt_lrt_batch(Lb):
        mx = np.zeros(Lb.shape[0], dtype=float)
        for u1, u2 in tilt_pairs:
            v = og.two_watson_lrt_batch(Lb, u1, u2, KAPPA_GRID, w_fixed=0.5)
            mx = np.maximum(mx, v)
        return mx

    tilt_sel = {}
    n_mc_tilt = 4000
    for name, rows, ne, nl in [
        ("Ali20_noCWD7", ali_ncwd, sum(1 for r in ali_ncwd if r["sp_type"] != "l"), sum(1 for r in ali_ncwd if r["sp_type"] == "l")),
        ("G17_noCWD8", g17_ncwd, sum(1 for r in g17_ncwd if r["sp_type"] != "l"), sum(1 for r in g17_ncwd if r["sp_type"] == "l")),
        ("Consensus22_noCWD8", cons_ncwd, sum(1 for r in cons_ncwd if r["sp_type"] != "l"), sum(1 for r in cons_ncwd if r["sp_type"] == "l")),
    ]:
        L_obs = extract_normals(rows)[None, :, :]
        obs_mx = float(max_tilt_lrt_batch(L_obs)[0])
        Lb_t = draw_sel_batch(n_mc_tilt, ne, nl)
        null_mx = max_tilt_lrt_batch(Lb_t)
        p_lee = float(np.mean(null_mx >= obs_mx))
        tilt_sel[name] = dict(N=ne + nl, max_lrt_25deg=round(obs_mx, 3), p_sel_look_elsewhere=round(p_lee, 4))
        print(f"  [25-deg tilt LEE sel-null] {name:20s}: max LRT={obs_mx:.3f}, p_sel_LEE={p_lee:.4f}")

    return dict(
        kernel_iso_max_err=round(iso_err, 6),
        energy_distance_RP2=ed_out,
        energy_distance_power_N33=ed_power,
        s301_selection_null=s301_sel,
        tilted_25deg_look_elsewhere_sel_null=tilt_sel,
    )


def _state_to_elements(r, v, t_ref, gm=og.GM_AS3_YR2):
    """Convert 3D state vector (r [as], v [as/yr]) at epoch t_ref to Keplerian elements."""
    rn = float(np.linalg.norm(r))
    vn2 = float(np.dot(v, v))
    L = np.cross(r, v)
    Ln = float(np.linalg.norm(L))
    Lh = L / Ln
    E_spec = 0.5 * vn2 - gm / rn
    a_el = -gm / (2.0 * E_spec)
    e_vec = np.cross(v, L) / gm - r / rn
    e_el = float(np.linalg.norm(e_vec))
    i_el = math.degrees(math.acos(np.clip(float(Lh[2]), -1.0, 1.0)))
    Om_el = math.degrees(math.atan2(float(Lh[0]), -float(Lh[1]))) % 360.0
    p_hat = np.array([math.cos(math.radians(Om_el)), math.sin(math.radians(Om_el)), 0.0])
    q_hat = np.cross(Lh, p_hat)
    om_el = math.degrees(math.atan2(float(np.dot(e_vec, q_hat)), float(np.dot(e_vec, p_hat)))) % 360.0
    P_hat = e_vec / e_el
    Q_hat = np.cross(Lh, P_hat)
    nu = math.atan2(float(np.dot(r, Q_hat)), float(np.dot(r, P_hat)))
    E_an = 2.0 * math.atan2(math.sqrt(1.0 - e_el) * math.sin(nu / 2.0), math.sqrt(1.0 + e_el) * math.cos(nu / 2.0))
    M_an = E_an - e_el * math.sin(E_an)
    n_m = math.sqrt(gm / (a_el**3))
    tp_el = t_ref - M_an / n_m
    return a_el, e_el, i_el, Om_el, om_el, tp_el


def run_diag_I_s42_zsign_audit(g17, cons, rng):
    """
    1. Quantify (a) best-fit quadratic astrometric residuals (3rd+ order jerk signal)
       and RV evolution of S42 across 2002-2015 (explaining G17 ast_order=2),
       2002-2019 (GRAVITY+2022b Appendix C Fig. C.1 / arXiv Fig. 6 NACO arc), and 2002-2021.57
       (GRAVITY+2022a Table 2 July 29, 2021 NW pointing at (-45, +45) mas), plus (b) sky/RV
       divergence between von Fellenberg+2022 Table 4 S42 (published June 9, 2022, before
       S42's fitted t_p=2022.59) and its exact single-epoch z -> -z mirror across
       t_ref in [2005, 2020].
    2. Check substituting GRAVITY Collaboration (2022a, A&A 657, A82, arXiv:2112.07477,
       Table 5) pre-pericenter S42 orbit into Consensus22_noCWD8, using the exact
       bit-for-bit Module 7A/7G baseline selection-filtered and pure-isotropic nulls
       (preserving strict monotonicity with Tables 6, 9, and 11b).
    3. Explicitly test the reflected S42 state anyway: single-star z-mirror across
       t_ref in [2005, 2022], and conservative 2^12 = 4,096 discrete branch enumeration
       (adding S42 as a 12th z_sign star) plus 1xG+deg posterior draws against the
       exact Module 7A/7G N_MC=50,000 nulls.
    """
    print("\n=== DIAGNOSTIC I: S42 ORBITAL-EVIDENCE AUDIT & CONSERVATIVE REFLECTED-S42 CHECK ===")
    u_black = og.edge_on_plane_normal(0.0)
    u_red = og.edge_on_plane_normal(90.0)
    pa_gp, _ = og.galactic_plane_pa_deg()
    u_gp1 = og.edge_on_plane_normal((pa_gp - 45.0) % 180.0)
    u_gp2 = og.edge_on_plane_normal((pa_gp + 45.0) % 180.0)

    cons_ncwd = [r for r in cons if int(r["is_cwd"]) == 0]
    s42_idx = [i for i, r in enumerate(cons_ncwd) if r["star"] == "S42"][0]
    s42 = cons_ncwd[s42_idx]
    s42_g17 = [r for r in g17 if r["star"] == "S42"][0]
    s42_gr22a = dict(a_as=0.41142, e=0.77385, i_deg=39.57, Omega_deg=309.60, omega_deg=48.29, tp_yr=2022.12)

    # Axial normal separations between G17, vF22, and GRAVITY+2022a (2112.07477 Table 5) S42
    L_g17 = og.orbit_normals([s42_g17["i_deg"]], [s42_g17["Omega_deg"]])[0]
    L_vf = og.orbit_normals([s42["i_deg"]], [s42["Omega_deg"]])[0]
    L_gr22a = og.orbit_normals([s42_gr22a["i_deg"]], [s42_gr22a["Omega_deg"]])[0]
    axial_angles = dict(
        g17_vs_vf22_deg=round(math.degrees(math.acos(min(1.0, abs(float(np.dot(L_g17, L_vf)))))), 2),
        g17_vs_gravity2022a_deg=round(math.degrees(math.acos(min(1.0, abs(float(np.dot(L_g17, L_gr22a)))))), 2),
        vf22_vs_gravity2022a_deg=round(math.degrees(math.acos(min(1.0, abs(float(np.dot(L_vf, L_gr22a)))))), 2),
    )
    print(f"  S42 axial separations: G17 vs vF22={axial_angles['g17_vs_vf22_deg']} deg, G17 vs GR22a={axial_angles['g17_vs_gravity2022a_deg']} deg, vF22 vs GR22a={axial_angles['vf22_vs_gravity2022a_deg']} deg")

    # 1a. Quadratic-fit astrometric residuals (3rd+ order jerk) & RV span over observing windows
    kms_per_asyr = og.R0_PC * 4.74047
    jerk_windows = {}
    for wlbl, t0, t1 in [
        ("2002_2015_G17", 2002.0, 2015.0),
        ("2002_2019_NACO", 2002.0, 2019.0),
        ("2002_2021_57_GRAVITY", 2002.0, 2021.57),
    ]:
        ts = np.linspace(t0, t1, 25)
        xs, ys, vzs = [], [], []
        for t in ts:
            rv, vv = og.state_vector_at_epoch(s42["a_as"], s42["e"], s42["i_deg"], s42["Omega_deg"], s42["omega_deg"], s42["tp_yr"], float(t))
            xs.append(rv[1] * 1000.0); ys.append(rv[0] * 1000.0); vzs.append(vv[2] * kms_per_asyr)
        xs, ys, vzs = np.array(xs), np.array(ys), np.array(vzs)
        tc = ts - np.mean(ts)
        px = np.polyval(np.polyfit(tc, xs, 2), tc)
        py = np.polyval(np.polyfit(tc, ys, 2), tc)
        res = np.hypot(xs - px, ys - py)
        jerk_windows[wlbl] = dict(
            max_quad_resid_mas=round(float(np.max(res)), 1),
            rms_quad_resid_mas=round(float(np.sqrt(np.mean(res**2))), 1),
            rv_start_kms=round(float(vzs[0]), 0),
            rv_end_kms=round(float(vzs[-1]), 0),
            rv_span_kms=round(float(np.max(vzs) - np.min(vzs)), 0),
        )
        jw = jerk_windows[wlbl]
        print(f"  S42 vF22 quadratic residual [{wlbl:20s}]: max={jw['max_quad_resid_mas']:4.1f} mas (rms={jw['rms_quad_resid_mas']:4.1f} mas), RV {jw['rv_start_kms']:+.0f}->{jw['rv_end_kms']:+.0f} (span {jw['rv_span_kms']:.0f} km/s)")

    # 1b. Sky position on 2021-07-29 (2021.57) vs GRAVITY+2022a NW pointing (-45, +45) mas
    a, e, inc, Om, om, tp = s42["a_as"], s42["e"], s42["i_deg"], s42["Omega_deg"], s42["omega_deg"], s42["tp_yr"]
    r0_08, v0_08 = og.state_vector_at_epoch(a, e, inc, Om, om, tp, 2008.0)
    am08, em08, im08, Omm08, omm08, tpm08 = _state_to_elements(np.array([r0_08[0], r0_08[1], -r0_08[2]]), v0_08, 2008.0)
    s42_mir08 = dict(a_as=am08, e=em08, i_deg=im08, Omega_deg=Omm08, omega_deg=omm08, tp_yr=tpm08)
    pos_2021_57 = {}
    for plbl, pr in [("G17", s42_g17), ("vF22", s42), ("GRAVITY2022a", s42_gr22a), ("vF22_zmirror_2008", s42_mir08)]:
        rv, _ = og.state_vector_at_epoch(pr["a_as"], pr["e"], pr["i_deg"], pr["Omega_deg"], pr["omega_deg"], pr["tp_yr"], 2021.57)
        ra_m, dec_m = rv[1] * 1000.0, rv[0] * 1000.0
        pos_2021_57[plbl] = dict(
            ra_mas=round(ra_m, 1), dec_mas=round(dec_m, 1),
            offset_from_NW_pointing_mas=round(math.hypot(ra_m - (-45.0), dec_m - 45.0), 1),
        )
        p21 = pos_2021_57[plbl]
        print(f"  S42 sky pos 2021.57 [{plbl:17s}]: ({p21['ra_mas']:+6.1f}, {p21['dec_mas']:+6.1f}) mas | offset from NW (-45,+45)={p21['offset_from_NW_pointing_mas']:5.1f} mas")

    # 1c. Sky/RV divergence of single-epoch z -> -z mirrors of vF22 S42 over 2002-2022.6
    epochs_naco = np.linspace(2002.0, 2019.0, 18)
    mirror_div = {}
    for t_ref in (2005.0, 2008.0, 2012.0, 2015.0, 2018.0, 2020.0):
        r0, v0 = og.state_vector_at_epoch(a, e, inc, Om, om, tp, t_ref)
        r0m = np.array([r0[0], r0[1], -r0[2]])
        am, em, im, Omm, omm, tpm = _state_to_elements(r0m, v0, t_ref)
        Lm_h = og.orbit_normals([im], [Omm])[0]
        dtheta = math.degrees(math.acos(min(1.0, abs(float(np.dot(L_vf, Lm_h))))))
        seps_naco, dvz_naco = [], []
        for t in epochs_naco:
            rp, vp = og.state_vector_at_epoch(a, e, inc, Om, om, tp, float(t))
            rm, vm = og.state_vector_at_epoch(am, em, im, Omm, omm, tpm, float(t))
            seps_naco.append(math.hypot(rp[0] - rm[0], rp[1] - rm[1]) * 1000.0)
            dvz_naco.append(abs(vp[2] - vm[2]) * kms_per_asyr)
        rp19, _ = og.state_vector_at_epoch(a, e, inc, Om, om, tp, 2019.0)
        rm19, _ = og.state_vector_at_epoch(am, em, im, Omm, omm, tpm, 2019.0)
        sep19 = math.hypot(rp19[0] - rm19[0], rp19[1] - rm19[1]) * 1000.0
        rp21, vp21 = og.state_vector_at_epoch(a, e, inc, Om, om, tp, 2021.57)
        rm21, vm21 = og.state_vector_at_epoch(am, em, im, Omm, omm, tpm, 2021.57)
        sep21 = math.hypot(rp21[0] - rm21[0], rp21[1] - rm21[1]) * 1000.0
        dvz21 = abs(vp21[2] - vm21[2]) * kms_per_asyr
        rp22, _ = og.state_vector_at_epoch(a, e, inc, Om, om, tp, 2022.6)
        rm22, _ = og.state_vector_at_epoch(am, em, im, Omm, omm, tpm, 2022.6)
        sep22 = math.hypot(rp22[0] - rm22[0], rp22[1] - rm22[1]) * 1000.0
        mirror_div[str(int(t_ref))] = dict(
            e_mir=round(em, 3), i_mir_deg=round(im, 2), Omega_mir_deg=round(Omm, 2),
            tp_mir_yr=round(tpm, 2), axial_shift_deg=round(dtheta, 1),
            max_sky_sep_2002_2019_mas=round(max(seps_naco), 1),
            sky_sep_2019_mas=round(sep19, 1),
            max_dvz_2002_2019_kms=round(max(dvz_naco), 0),
            sky_sep_2021_57_mas=round(sep21, 1),
            dvz_2021_57_kms=round(dvz21, 0),
            sky_sep_2022_6_mas=round(sep22, 1),
        )
        md = mirror_div[str(int(t_ref))]
        print(f"  S42 mirror @ {int(t_ref)}: mir(i={md['i_mir_deg']:5.2f}, Om={md['Omega_mir_deg']:6.2f}, e={md['e_mir']:.3f}, dth={md['axial_shift_deg']:4.1f} deg) | max_sep(02-19)={md['max_sky_sep_2002_2019_mas']:5.1f} mas, max_dvz={md['max_dvz_2002_2019_kms']:5.0f} km/s | sep(2021.57)={md['sky_sep_2021_57_mas']:5.1f} mas, sep(2022.6)={md['sky_sep_2022_6_mas']:5.1f} mas")

    # Replay exact bit-for-bit Module 7A/7G N_MC=50,000 pure-isotropic & baseline selection nulls for N=33 (25e, 8l)
    rng_7a = np.random.default_rng(20261231)
    base_e = ra.simulate_selection(rng_7a, 200000, gamma=2.8, e_mode="thermal", R_fov_as=1.0, snr_acc_min=8.0)
    base_l = ra.simulate_selection(rng_7a, 200000, gamma=1.2, e_mode="thermal", R_fov_as=1.0, snr_acc_min=8.0)
    pe_all, pl_all = base_e["abs_ci_sample"], base_l["abs_ci_sample"]
    for N_skip, ne_skip, nl_skip in ((32, 25, 7), (32, 24, 8)):
        for _ in range(20):
            _ = og.sample_isotropic_normals(rng_7a, 2500, N_skip)
            _ = ra._draw_sel_normals(rng_7a, pe_all, pl_all, ne_skip, nl_skip, 2500)
    iso_eq, sel_eq = [], []
    for _ in range(20):
        Lb_i = og.sample_isotropic_normals(rng_7a, 2500, 33)
        iso_eq.append(og.two_watson_lrt_batch(Lb_i, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14))
        Lb_s = ra._draw_sel_normals(rng_7a, pe_all, pl_all, 25, 8, 2500)
        sel_eq.append(og.two_watson_lrt_batch(Lb_s, u_black, u_red, KAPPA_GRID, w_fixed=0.5, n_em=14))
    null_iso = np.sort(np.concatenate(iso_eq))
    null_sel = np.sort(np.concatenate(sel_eq))

    def p_from(arr, val):
        return float((len(arr) - np.searchsorted(arr, val, side="left")) / len(arr))

    L_nom = extract_normals(cons_ncwd)
    la_nom = og.two_watson_loglik_ratio(L_nom, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
    lg_nom = og.two_watson_loglik_ratio(L_nom, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
    assert round(p_from(null_sel, la_nom), 4) == 0.1516 and round(p_from(null_sel, lg_nom), 4) == 0.0658, \
        "Replayed Module 7A/7G null distribution mismatch!"

    # 2. Substituting GRAVITY+2022a (2112.07477 Table 5) S42 into Consensus22_noCWD8
    L_gr = L_nom.copy()
    L_gr[s42_idx] = L_gr22a
    la_gr = og.two_watson_loglik_ratio(L_gr, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
    lg_gr = og.two_watson_loglik_ratio(L_gr, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
    gr22a_sub = dict(
        lrt_090=round(la_gr, 3), p_iso_090=round(p_from(null_iso, la_gr), 4), p_sel_090=round(p_from(null_sel, la_gr), 4),
        lrt_gp45=round(lg_gr, 3), p_iso_gp45=round(p_from(null_iso, lg_gr), 4), p_sel_gp45=round(p_from(null_sel, lg_gr), 4),
    )
    print(f"  GRAVITY+2022a S42 substitution: 0/90 LRT={gr22a_sub['lrt_090']:.3f} (p_sel={gr22a_sub['p_sel_090']:.4f}) | GP45 LRT={gr22a_sub['lrt_gp45']:.3f} (p_sel={gr22a_sub['p_sel_gp45']:.4f})")

    # 3a. Single-star reflected S42 state across t_ref in [2005, 2022]
    reflected_only = {}
    for t_ref in (2005.0, 2008.0, 2012.0, 2015.0, 2018.0, 2020.0, 2021.0, 2022.0):
        Lm = og.mirror_z_orbit_normal(a, e, inc, Om, om, tp, t_ref=t_ref)
        L_t = L_nom.copy()
        L_t[s42_idx] = Lm
        la = og.two_watson_loglik_ratio(L_t, u_black, u_red, KAPPA_GRID, w_fixed=0.5)["lrt"]
        lg = og.two_watson_loglik_ratio(L_t, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)["lrt"]
        reflected_only[str(int(t_ref))] = dict(
            mean_abs_ci=round(float(np.mean(np.abs(L_t[:, 2]))), 3),
            lrt_090=round(la, 3), p_iso_090=round(p_from(null_iso, la), 4), p_sel_090=round(p_from(null_sel, la), 4),
            lrt_gp45=round(lg, 3), p_iso_gp45=round(p_from(null_iso, lg), 4), p_sel_gp45=round(p_from(null_sel, lg), 4),
        )
        ro = reflected_only[str(int(t_ref))]
        print(f"  Flip S42 only @ {int(t_ref)}: <|ci|>={ro['mean_abs_ci']:.3f} | 0/90 p_sel={ro['p_sel_090']:.4f} (LRT={ro['lrt_090']:.3f}) | GP45 p_sel={ro['p_sel_gp45']:.4f} (LRT={ro['lrt_gp45']:.3f})")

    # 3b. Conservative 2^12 = 4,096 discrete enumeration treating S42 as z_sign (at t_ref = 2008, 2012, 2015)
    enum_2p12 = {}
    for t_s42 in (2008.0, 2012.0, 2015.0):
        L_alt = L_nom.copy()
        didx = []
        for idx, r in enumerate(cons_ncwd):
            deg = "z_sign" if r["star"] == "S42" else r.get("degeneracy", "full_3d")
            if deg == "no_rv":
                L_alt[idx] = og.mirror_no_rv_orbit_normal(L_nom[idx]); didx.append(idx)
            elif deg == "z_sign":
                tr = t_s42 if r["star"] == "S42" else 2008.0
                L_alt[idx] = og.mirror_z_orbit_normal(r["a_as"], r["e"], r["i_deg"], r["Omega_deg"], r["omega_deg"], r["tp_yr"], t_ref=tr); didx.append(idx)
        K = len(didx)
        n_comb = 1 << K
        L_comb = np.broadcast_to(L_nom[None, :, :], (n_comb, len(cons_ncwd), 3)).copy()
        for bit, si in enumerate(didx):
            L_comb[((np.arange(n_comb) >> bit) & 1) == 1, si, :] = L_alt[si]
        lrt_a = og.two_watson_lrt_batch(L_comb, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
        lrt_g = og.two_watson_lrt_batch(L_comb, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)
        pa_sel = np.array([p_from(null_sel, v) for v in lrt_a])
        pg_sel = np.array([p_from(null_sel, v) for v in lrt_g])
        pa_iso = np.array([p_from(null_iso, v) for v in lrt_a])
        pg_iso = np.array([p_from(null_iso, v) for v in lrt_g])
        mci_c = np.mean(np.abs(L_comb[:, :, 2]), axis=1)
        entry = dict(
            K=K, n_combinations=n_comb, s42_t_ref=t_s42,
            mean_abs_ci_range=[round(float(np.min(mci_c)), 3), round(float(np.max(mci_c)), 3)],
            ali_090=dict(
                max_lrt=round(float(np.max(lrt_a)), 3),
                min_p_iso=round(float(np.min(pa_iso)), 4), med_p_iso=round(float(np.median(pa_iso)), 4),
                min_p_sel=round(float(np.min(pa_sel)), 4), med_p_sel=round(float(np.median(pa_sel)), 4),
                n_sel_lt_005=int(np.sum(pa_sel < 0.05)), frac_sel_lt_005=round(float(np.mean(pa_sel < 0.05)), 4),
            ),
            gp45=dict(
                max_lrt=round(float(np.max(lrt_g)), 3),
                min_p_iso=round(float(np.min(pg_iso)), 4), med_p_iso=round(float(np.median(pg_iso)), 4),
                min_p_sel=round(float(np.min(pg_sel)), 4), med_p_sel=round(float(np.median(pg_sel)), 4),
                n_sel_lt_005=int(np.sum(pg_sel < 0.05)), frac_sel_lt_005=round(float(np.mean(pg_sel < 0.05)), 4),
            ),
        )
        # Also 1xG+deg posterior draws for t_s42 == 2008.0
        if t_s42 == 2008.0:
            n_post = 2000
            Ld = np.empty((n_post, len(cons_ncwd), 3))
            for idx, r in enumerate(cons_ncwd):
                incs = np.clip(rng.normal(r["i_deg"], max(0.01, r["di_deg"]), size=n_post), 0.01, 179.99)
                Oms = rng.normal(r["Omega_deg"], max(0.01, r["dOmega_deg"]), size=n_post)
                Li = og.orbit_normals(incs, Oms)
                if idx in didx:
                    fl = rng.uniform(0.0, 1.0, size=n_post) < 0.5
                    if r["star"] != "S42" and r["degeneracy"] == "no_rv":
                        Li[fl] = og.mirror_no_rv_orbit_normal(Li[fl])
                    else:
                        Lm = L_alt[idx]
                        im_p = math.degrees(math.acos(np.clip(Lm[2], -1.0, 1.0)))
                        omm_p = math.degrees(math.atan2(Lm[0], -Lm[1])) % 360.0
                        Li[fl] = og.orbit_normals(
                            np.clip(rng.normal(im_p, max(0.01, r["di_deg"]), int(np.sum(fl))), 0.01, 179.99),
                            rng.normal(omm_p, max(0.01, r["dOmega_deg"]), int(np.sum(fl))),
                        )
                Ld[:, idx, :] = Li
            la_p = og.two_watson_lrt_batch(Ld, u_black, u_red, KAPPA_GRID, w_fixed=0.5)
            lg_p = og.two_watson_lrt_batch(Ld, u_gp1, u_gp2, KAPPA_GRID, w_fixed=0.5)
            pa_p = np.array([p_from(null_sel, v) for v in la_p])
            pg_p = np.array([p_from(null_sel, v) for v in lg_p])
            entry["post_1xG_deg_ali_sel_5_50_95"] = [round(float(np.percentile(pa_p, q)), 4) for q in (5, 50, 95)]
            entry["post_1xG_deg_ali_sel_frac_lt005"] = round(float(np.mean(pa_p < 0.05)), 4)
            entry["post_1xG_deg_gp45_sel_5_50_95"] = [round(float(np.percentile(pg_p, q)), 4) for q in (5, 50, 95)]
            entry["post_1xG_deg_gp45_sel_frac_lt005"] = round(float(np.mean(pg_p < 0.05)), 4)
        enum_2p12[f"s42_tref_{int(t_s42)}"] = entry
        ea, eg = entry["ali_090"], entry["gp45"]
        print(f"  Conservative 2^{K}={n_comb} (S42 t_ref={int(t_s42)}): 0/90 min/med p_sel={ea['min_p_sel']:.4f}/{ea['med_p_sel']:.4f} (<0.05: {ea['n_sel_lt_005']}/{n_comb}) | GP45 min/med p_sel={eg['min_p_sel']:.4f}/{eg['med_p_sel']:.4f} (<0.05: {eg['n_sel_lt_005']}/{n_comb})")

    return dict(
        axial_angles_deg=axial_angles,
        s42_quadratic_residuals_jerk=jerk_windows,
        s42_sky_pos_2021_57_vs_NW_pointing=pos_2021_57,
        s42_zmirror_trajectory_divergence=mirror_div,
        gravity2022a_s42_substitution=gr22a_sub,
        s42_reflected_only_by_epoch=reflected_only,
        conservative_2p12_enum_with_s42_zsign=enum_2p12,
    )


def main():
    rng = np.random.default_rng(20261228)
    rng_g = np.random.default_rng(2026123177)
    rng_h = np.random.default_rng(2026123199)
    rng_i = np.random.default_rng(20270101)
    g17 = load_csv("gillessen2017_orbits.csv")
    ali = load_csv("ali2020_orbits.csv")
    cons = load_csv("consensus2022_orbits.csv")
    vf22 = load_csv("vonfellenberg2022_orbits.csv")
    p_short = load_csv("peissker_short_orbits.csv")
    p24 = load_csv("peissker2024_dusty.csv")

    cond_sets = [
        ("Ali20_ALL", ali),
        ("Ali20_noCWD7", [r for r in ali if int(r["is_cwd"]) == 0]),
        ("G17_noCWD8", [r for r in g17 if int(r["is_cwd"]) == 0]),
        ("G17_noCWD8_late", [r for r in g17 if int(r["is_cwd"]) == 0 and r["sp_type"] == "l"]),
        ("G17_noCWD8_a<0.5", [r for r in g17 if int(r["is_cwd"]) == 0 and 0 < r["a_as"] < 0.5]),
        ("G17_noCWD8_a>=0.5", [r for r in g17 if int(r["is_cwd"]) == 0 and (r["a_as"] >= 0.5 or r["a_as"] < 0)]),
        ("Consensus22_noCWD8", [r for r in cons if int(r["is_cwd"]) == 0]),
        ("Consensus22_noCWD8_early", [r for r in cons if int(r["is_cwd"]) == 0 and r["sp_type"] == "e"]),
        ("Consensus22_noCWD8_late", [r for r in cons if int(r["is_cwd"]) == 0 and r["sp_type"] == "l"]),
        ("Consensus22_noCWD8_a<0.5", [r for r in cons if int(r["is_cwd"]) == 0 and 0 < r["a_as"] < 0.5]),
        ("Consensus22_noCWD8_a>=0.5", [r for r in cons if int(r["is_cwd"]) == 0 and (r["a_as"] >= 0.5 or r["a_as"] < 0)]),
        ("Consensus22+PShort_noCWD", [r for r in (cons + p_short) if int(r["is_cwd"]) == 0]),
        ("Peissker24_Dusty_ALL", p24),
    ]

    res = dict(
        diag_A_conditional_azimuth=run_diag_A_conditional_azimuth(cond_sets, rng, n_mc=20000),
        diag_B_pa_vs_omega=run_diag_B_pa_vs_omega(g17, ali, cons, p_short, rng),
        diag_C_zsign_and_outer=run_diag_C_zsign_and_outer_selection(g17, cons, rng),
        diag_D_dusty_girdle=run_diag_D_dusty_girdle(p24, rng),
        diag_E_ha_bug_and_m4_conv=run_diag_E_ha_bug_and_m4_conv(cons, rng),
        diag_F_s301_and_tilted_pole=run_diag_F_s301_and_tilted_pole(cons, rng),
        diag_G_bayes_factors_and_robustness=run_diag_G_bayes_factors_and_robustness(g17, ali, cons, p_short, rng_g),
        diag_H_energy_distance_and_tilted_s301=run_diag_H_energy_distance_and_tilted_s301(g17, ali, cons, vf22, p_short, p24, rng_h),
        diag_I_s42_zsign_audit=run_diag_I_s42_zsign_audit(g17, cons, rng_i),
    )
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved deep diagnostics to {OUT_JSON}")


if __name__ == "__main__":
    main()
