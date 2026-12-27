#!/usr/bin/env python3
"""
Targeted deep diagnostics for PC-009033:
  A. Inclination-conditioned azimuthal tests (decoupling edge-on |cos i| from
     azimuthal two-plane clustering at Ali N-S/E-W and GP+/-45 orientations).
  B. Projected major-axis PA (PA_maj) vs orbital plane line-of-nodes (Omega)
     across Ali+2020, Gillessen+2017, and Consensus2022.
  C. Exact z <-> -z branch autopsy for all 10 z_sign stars + matched-(a,e)
     projected-FOV selection test for the 14 outer (a >= 0.5'') stars.
  D. Peissker+2024 13 dusty objects: prolate single-plane vs oblate edge-on
     girdle decomposition + inclination-conditioned Red-plane test.

Saves structured output to submission/PC-009033/deep_diagnostics.json.
"""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy import stats

import orbit_geom as og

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
    Hold each star's EXACT inclination i_k fixed and randomize ONLY its line of nodes
    Omega_k ~ Uniform[0, 2*pi). Under this inclination-conditioned (equatorial/girdle)
    null, any remaining signal in the targeted Ali/GP45 LRT, Bingham S, or C4 must come
    strictly from azimuthal plane clustering (NOT from an edge-on inclination excess).
    """
    print("\n=== DIAGNOSTIC A: INCLINATION-CONDITIONED AZIMUTHAL TESTS (FIXED {i_k}, RANDOM Omega_k) ===")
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


def main():
    rng = np.random.default_rng(20261228)
    g17 = load_csv("gillessen2017_orbits.csv")
    ali = load_csv("ali2020_orbits.csv")
    cons = load_csv("consensus2022_orbits.csv")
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
    )
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved deep diagnostics to {OUT_JSON}")


if __name__ == "__main__":
    main()
