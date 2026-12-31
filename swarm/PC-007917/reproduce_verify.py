#!/usr/bin/env python3
"""
Self-contained verification & table reproduction script for PC-007917.
No external temporary dependencies; runs in ~85 seconds on 1 CPU core.

Reproduces and verifies:
  1. Synthetic analytical checks:
     - Two-slider instantaneous non-identifiability counterexample (State A vs State B)
     - 100-slider continuous distribution test
     - 2-particle 1-contact raw-IK non-identifiability certificate (Theorem 3b)
     - Coulomb-admissible 3-contact static-equilibrium VW-vs-IK certificates (Theorem 3c)
  2. Fresh 2D simulation checks (power balance, standard resistance-matrix rate-jump
     virtual-work identity & Wang & Brady Eq. 66 force/torque transmission [Sec. 2.1,
     arXiv:1506.08481 Eqs. 64-66], Theorem 2 asymmetric modulus dG^fast, Theorem 4
     Consequence 1 individual small-s slopes D_+/s & D_-/s, per-contact M(0.25)
     error-budget decomposition, and midpoint loop reversibility) on both sides of
     jamming (phi = 0.80, 0.86) and nonlinear Hertzian (phi = 0.84).
  3. Fresh 3D sphere suspension checks (saved N=64 check_3d.json + fresh N=32 check,
     including individual small-s D_+/s and D_-/s verification).
  4. Full 12-phase cycle evaluation on all 6 converged midpoint loops_*.npz datasets
     against BOTH virtual-work targets AND raw Irving-Kirkwood contact forces,
     explicitly compared against the zero-sliding baseline (sigma_res, 0) and
     exact virtual-work / exact-IK-sliding oracles, plus parameter-free M(S),
     cessation bias sHC/sC, and exact LP identifiability bounds.
  5. Summary printout of conv_part1.json, conv_part2.json, and conv_loops_substep.json.
"""
import json
import os
import numpy as np

from scipy.sparse.linalg import spsolve
from sim2d_fast import FastSuspension2D
from sim3d_check import Suspension3D
from rjtml_protocol import (
    solve_rjtml_nnls,
    compute_lp_slide_bounds,
    run_synthetic_checks,
)

HERE = os.path.dirname(os.path.abspath(__file__))


def rms(a):
    return float(np.sqrt(np.mean(np.asarray(a, dtype=float) ** 2)))


def check_fresh_2d():
    print("\n=== 2. FRESH 2D CHECKS (Sec. 2.1 Resistance-Matrix Split, Thm 2, Thm 4 Small-s & Midpoint Reversibility) ===")
    for (phi, g0, om, law) in [(0.80, 0.05, 0.1, 'hookean'), (0.86, 0.05, 1.0, 'hookean'), (0.84, 0.05, 0.1, 'hertzian')]:
        sim = FastSuspension2D(N=64, phi=phi, mu=0.5, k_n=1000.0, delta_r=1e-2, law=law, seed=42)
        n_steps = 80
        dt = (2.0 * np.pi / om) / n_steps
        tot = n_steps + n_steps // 6
        for k in range(tot):
            sim.step(g0 * om * np.cos(om * (k + 0.5) * dt), dt)
        gd = g0 * om * np.cos(om * tot * dt)
        st = sim.copy_state()
        d = sim.solve_instantaneous(gd, return_details=True)
        d0 = sim.solve_instantaneous(0.0, return_details=True)
        d2 = sim.solve_instantaneous(2.0 * gd)
        eta_fd = (d2['sigma'] - d0['sigma']) / (2.0 * gd)
        vw_err = abs(d['sigma_res'] - (d['sr_n'] + d['sr_stk'] + d['sr_sld']))
        pyth_err = abs(d['P_H'] - (d['eta_H_pure'] * gd * gd + d0['P_H']))
        dg = 1e-8; gf = 1e6 * sim.k_n; dtp = dg / gf
        sgn = 1.0 if gd >= 0.0 else -1.0
        p = sim.clone()
        p.set_state(st); p.step_fast(+sgn * gf, dtp); sp = p.solve_instantaneous(0.0)['sigma']
        p.set_state(st); p.step_fast(-sgn * gf, dtp); sm = p.solve_instantaneous(0.0)['sigma']
        dG_obs = sgn * (d['sigma_res'] - sm) / dg - sgn * (sp - d['sigma_res']) / dg
        dG_rel = abs(dG_obs - d['dG_exact']) / (abs(d['dG_exact']) + 1e-12)
        assert d['power_res'] < 1e-12, f"power_res too large: {d['power_res']}"
        assert abs(eta_fd - d['eta_H_pure']) < 1e-12, "eta_H_pure mismatch"
        assert vw_err < 1e-12, "virtual-work mismatch"
        assert pyth_err < 1e-12, f"Pythagorean dissipation mismatch: {pyth_err}"
        assert dG_rel < 1e-5, f"dG mismatch: {dG_obs} vs {d['dG_exact']} (rel={dG_rel})"

        # Quick midpoint loop reversibility check on L_-(0.05) at ds_sub=1.5e-3
        q = sim.clone(); q.set_state(st)
        s_chk = 0.05; gp_chk = 1e4 * sim.k_n
        n_chk = int(np.ceil(s_chk / 1.5e-3)); dtt = (s_chk / n_chk) / gp_chk
        for _ in range(n_chk): q.step_fast_midpoint(-sgn * gp_chk, dtt)
        for _ in range(n_chk): q.step_fast_midpoint(+sgn * gp_chk, dtt)
        de = q.solve_instantaneous(0.0, return_details=True)
        dx = q.x - st['x']; dx -= np.rint(dx / sim.L) * sim.L
        dy = q.y - st['y']; dy -= np.rint(dy / sim.L) * sim.L
        ret_disp = float(np.max(np.hypot(dx, dy)))
        d_sr_n = abs(de['sr_n'] - d0['sr_n'])
        assert ret_disp < 1e-4 and d_sr_n < 1e-3, f"midpoint loop reversibility check failed: {ret_disp}, {d_sr_n}"

        # Microscopic yield-strain separation + Wang & Brady Eq. (66) force/torque transmission
        # + Theorem 4 Consequence 1 individual small-s Dp/s and Dm/s
        ii, jj, _, _, _, delta, nx, ny, tx, ty, li, lj, en, et, _, _ = sim._pair_geom_and_lub()
        act = delta > 0.0
        fna, kna, kta = sim._normal_force_and_stiff(delta[act])
        ia, ja = ii[act], jj[act]
        da = delta[act]
        xia = sim._get_xi_arr(ia, ja, da)
        fta = np.clip(kta * xia, -sim.mu * fna, sim.mu * fna)
        ur = d['u_rate']
        F_C = np.zeros(3 * sim.N)
        fcx = fna * nx[act] - fta * tx[act]; fcy = fna * ny[act] - fta * ty[act]
        np.add.at(F_C, 3 * ja, fcx); np.add.at(F_C, 3 * ja + 1, fcy); np.add.at(F_C, 3 * ja + 2, lj[act] * fta)
        np.add.at(F_C, 3 * ia, -fcx); np.add.at(F_C, 3 * ia + 1, -fcy); np.add.at(F_C, 3 * ia + 2, li[act] * fta)
        sHC_eq66 = -float(np.dot(ur, F_C)) / sim.A
        sHC_rot = -float(np.dot(ur[2::3], F_C[2::3])) / sim.A
        eq66_err = abs(sHC_eq66 - d['sigma_H_from_C'])
        torque_share = abs(sHC_rot) / (abs(sHC_eq66) + 1e-12)
        assert eq66_err < 1e-12, f"Eq. 66 mismatch: {eq66_err}"

        vnr = (ur[3*ja]-ur[3*ia])*nx[act] + (ur[3*ja+1]-ur[3*ia+1])*ny[act] + en[act]
        vtr = (ur[3*ja]-ur[3*ia])*tx[act] + (ur[3*ja+1]-ur[3*ia+1])*ty[act] - (li[act]*ur[3*ia+2]+lj[act]*ur[3*ja+2]) + et[act]
        ui = d['u']; vni = (ui[3*ja]-ui[3*ia])*nx[act] + (ui[3*ja+1]-ui[3*ia+1])*ny[act] + en[act]*gd
        vti = (ui[3*ja]-ui[3*ia])*tx[act] + (ui[3*ja+1]-ui[3*ia+1])*ty[act] - (li[act]*ui[3*ia+2]+lj[act]*ui[3*ja+2]) + et[act]*gd
        inv_a = (2.0 / 3.0) if sim.law == 'hertzian' else 1.0
        at_c = np.abs(fta) >= sim.mu * fna * (1.0 - 1e-10)
        sg_t = np.where(fta >= 0.0, 1.0, -1.0)
        sl_m = at_c & (fta * (vti - inv_a * sg_t * sim.mu * kna * (-vni) / kta) > 0.0)
        w_c = kta * (vtr ** 2) / sim.A
        sy_c = (sim.mu * fna) / (kta * np.abs(vtr) + 1e-15)
        sy_sl = float(np.sum(w_c[sl_m] * sy_c[sl_m]) / (np.sum(w_c[sl_m]) + 1e-15)) if np.any(sl_m) else 0.0
        sy_st = float(np.sum(w_c[~at_c] * sy_c[~at_c]) / (np.sum(w_c[~at_c]) + 1e-15)) if np.any(~at_c) else 0.0

        # Exact individual small-s loop slopes Dp/s (q_c > 0) and Dm/s (q_c < 0)
        q_c = sgn * (sg_t * kta * vtr + inv_a * sim.mu * kna * vnr)
        term_c = (kta * vtr**2 + inv_a * sg_t * sim.mu * kna * vnr * vtr) / sim.A
        Dp_sl_ex = float(np.sum(term_c[at_c & (q_c > 0.0)]))
        Dm_sl_ex = float(np.sum(term_c[at_c & (q_c < 0.0)]))
        s_tiny = 1e-7; dtp_tiny = s_tiny / gf
        ql = sim.clone()
        ql.set_state(st); ql.step_fast_midpoint(+sgn * gf, dtp_tiny); ql.step_fast_midpoint(-sgn * gf, dtp_tiny)
        Dp_sl_obs = sgn * (d['sigma_res'] - ql.solve_instantaneous(0.0)['sigma']) / s_tiny
        ql.set_state(st); ql.step_fast_midpoint(-sgn * gf, dtp_tiny); ql.step_fast_midpoint(+sgn * gf, dtp_tiny)
        Dm_sl_obs = sgn * (ql.solve_instantaneous(0.0)['sigma'] - d['sigma_res']) / s_tiny
        assert abs(Dp_sl_obs - Dp_sl_ex) / (abs(Dp_sl_ex) + 1e-9) < 1e-4
        assert abs(Dm_sl_obs - Dm_sl_ex) < 1e-3 * max(1.0, abs(Dp_sl_ex))

        # Per-contact M(S=0.25) error-budget decomposition: constant-f_n Masing saturation vs
        # opened-and-reloaded contacts vs closed-unsaturated (compressive cone widening) contacts
        S_bud = 0.25; sr_t_s = sgn * (d0['sr_stk'] + d0['sr_sld'])
        fy_b = sim.mu * fna; avt_b = np.abs(vtr)
        rc_b = np.where(fy_b > 0.0, (sgn * np.where(vtr >= 0.0, 1.0, -1.0) * fta) / np.maximum(fy_b, 1e-30), 0.0)
        sy_b = np.where(avt_b > 1e-15, fy_b / (kta * np.maximum(avt_b, 1e-15)), np.inf)
        M_mas_b = float(0.5 * np.sum(np.where(
            np.isfinite(sy_b),
            w_c * (np.clip(S_bud - (1.0 - rc_b) * sy_b, 0.0, (1.0 + rc_b) * sy_b)
                   - np.clip(S_bud - (1.0 + rc_b) * sy_b, 0.0, (1.0 - rc_b) * sy_b)),
            0.0,
        )))
        keys_b = [(int(ia[k]), int(ja[k])) for k in range(len(ia))]
        nsub_b = int(np.ceil(S_bud / 2.5e-3)); dtt_b = (S_bud / nsub_b) / gp_chk
        opened_b = np.zeros(len(ia), dtype=bool); ft_end_b = {}
        for lbl_b, dsgn_b in [('+', +sgn), ('-', -sgn)]:
            qb_m = sim.clone(); qb_m.set_state(st)
            for _ in range(nsub_b):
                qb_m.step_fast_midpoint(dsgn_b * gp_chk, dtt_b)
                for k_i, key_i in enumerate(keys_b):
                    if key_i not in qb_m.xi:
                        opened_b[k_i] = True
            for _ in range(nsub_b):
                qb_m.step_fast_midpoint(-dsgn_b * gp_chk, dtt_b)
                for k_i, key_i in enumerate(keys_b):
                    if key_i not in qb_m.xi:
                        opened_b[k_i] = True
            ft_end_b[lbl_b] = np.array([
                np.clip(kta[k_i] * qb_m.xi.get(keys_b[k_i], 0.0), -fy_b[k_i], fy_b[k_i]) for k_i in range(len(ia))
            ])
        err_c_b = -sgn * vtr * (ft_end_b['+'] + ft_end_b['-']) / (2.0 * sim.A)
        sat_b = (np.abs(ft_end_b['+']) >= 0.999 * fy_b) & (np.abs(ft_end_b['-']) >= 0.999 * fy_b)
        cat_open_b = (~sat_b) & opened_b
        cat_closed_b = (~sat_b) & (~opened_b)
        assert abs(np.sum(err_c_b[sat_b])) / (abs(sr_t_s) + 1e-12) < 1e-3

        print(f"  2D {law[:4]} phi={phi:.2f}: pres={d['power_res']:.2e}, eta_err={abs(eta_fd-d['eta_H_pure']):.2e}, "
              f"vw_err={vw_err:.2e}, eq66_err={eq66_err:.2e} (torque={100*torque_share:.1f}%), pyth_err={pyth_err:.2e}, "
              f"dG_rel={dG_rel:.2e}, mid_ret={ret_disp:.2e}, |d_sr_n|={d_sr_n:.2e}, sy_int/sy_sl={sy_st/(sy_sl+1e-15):.2f}x\n"
              f"    small-s loops (s=1e-7): Dp/s={Dp_sl_obs:.5f} (ex={Dp_sl_ex:.5f}), "
              f"Dm/s={Dm_sl_obs:+.5f} (ex={Dm_sl_ex:+.5f}, n_cone-={int(np.sum(at_c & (q_c < 0.0)))})\n"
              f"    M(0.25) budget: M_masing_sat={(M_mas_b-sr_t_s)/sr_t_s:+.2%}, "
              f"tot={np.sum(err_c_b)/sr_t_s:+.2%} = sat({int(np.sum(sat_b))}:{np.sum(err_c_b[sat_b])/sr_t_s:+.2%}) "
              f"+ opened({int(np.sum(cat_open_b))}:{np.sum(err_c_b[cat_open_b])/sr_t_s:+.2%}) "
              f"+ closed_unsat({int(np.sum(cat_closed_b))}:{np.sum(err_c_b[cat_closed_b])/sr_t_s:+.2%})")

        # C^1-smooth continuous non-cloning burst check (gp_hat=0.10, no rate jump or state cloning)
        dg_p = 1e-7; gd_peak = 0.10 * sim.k_n; T_b = 2.0 * np.pi * dg_p / gd_peak; n_c = 64; dt_p = T_b / n_c
        qb = sim.clone(); qb.set_state(st)
        sig0_b = qb.solve_instantaneous(gd)['sigma']
        sigs_b = {}
        dg_peak_eff = 0.0
        for j in range(n_c):
            tau_m = (j + 0.5) * dt_p
            s_half = 1.0 if tau_m < 0.5 * T_b else -1.0
            gd_p_m = s_half * gd_peak * np.sin(4.0 * np.pi * tau_m / T_b)
            if j < n_c // 4:
                dg_peak_eff += gd_p_m * dt_p
            qb.step_fast_midpoint(gd + gd_p_m, dt_p)
            if j + 1 in (n_c // 8, 3 * n_c // 8, n_c):
                tau_e = (j + 1) * dt_p
                gd_e = gd + (0.0 if j + 1 == n_c else gd_peak * np.sin(4.0 * np.pi * tau_e / T_b))
                sigs_b[j + 1] = qb.solve_instantaneous(gd_e)['sigma']
        eta_b = (sigs_b[n_c // 8] - sigs_b[3 * n_c // 8]) / (2.0 * gd_peak)
        sres_b = sig0_b - eta_b * gd
        dG_b = (sig0_b - sigs_b[n_c]) / dg_peak_eff
        eta_b_err = abs(eta_b - d['eta_H_pure']) / d['eta_H_pure']
        sres_b_err = abs(sres_b - d['sigma_res']) / abs(d['sigma_res'])
        dG_b_err = abs(dG_b - d['dG_exact']) / (abs(d['dG_exact']) + 1e-12)
        assert eta_b_err < 1e-5 and sres_b_err < 1e-5 and dG_b_err < 1e-2
        print(f"    C1-burst (gp_hat=0.10): eta_err={eta_b_err:.2e}, sres_err={sres_b_err:.2e}, dG_rel={dG_b_err:.2e}")


def check_fresh_3d():
    print("\n=== 3. FRESH 3D CHECKS (Sec. 2.1 Resistance-Matrix Split, Thm 2 & Thm 4 Small-s; saved N=64 + fresh N=32) ===")
    with open(os.path.join(HERE, 'check_3d.json')) as f:
        c3 = json.load(f)
    for k in ['phi_058', 'phi_064']:
        r = c3[k]
        dG_rel = abs(r['dG_obs'] - r['dG_exact']) / (abs(r['dG_exact']) + 1e-12)
        sr_t = r['sr_stk'] + r['sr_sld']
        assert r['pyth_err'] < 1e-12 and r['max_ret_disp_Lm'] < 5e-5 and abs(r['spurious_d_sr_n_Lm']) < 2e-4
        print(f"  saved 3D N=64 {k}: pres={r['power_res']:.2e}, pyth={r['pyth_err']:.2e}, sHC/sC={r['sigma_H_from_C']/(abs(r['sigma_C'])+1e-12):+.4f}, "
              f"dG_rel={dG_rel:.2e}, Dm0/s={r['Dm'][0]/r['s_grid'][0]:+.4f}, M/sr_t={r['M_max']/sr_t:.3f} (|dx|={r['max_ret_disp_Lm']:.2e}), "
              f"sr_sld/sC_sld={r['sr_sld']/(r['sigma_C_t_slide']+1e-12):.2f}x")
    sim = Suspension3D(N=32, phi=0.60, mu=0.5, k_n=1000.0, seed=7)
    for k in range(15):
        sim.step_fast(0.05 * 0.5 * np.cos(0.1 * k), 0.1)
    d = sim.solve_instantaneous(0.025, return_details=True)
    vw_err = abs(d['sigma_res'] - (d['sr_n'] + d['sr_stk'] + d['sr_sld']))
    st3 = sim.copy_state()
    dg3 = 1e-8; gf3 = 1e6 * sim.k_n; dtp3 = dg3 / gf3
    p3 = sim.clone()
    p3.set_state(st3); p3.step_fast(+gf3, dtp3); sp3 = p3.solve_instantaneous(0.0)['sigma']
    p3.set_state(st3); p3.step_fast(-gf3, dtp3); sm3 = p3.solve_instantaneous(0.0)['sigma']
    dG3_obs = (d['sigma_res'] - sm3) / dg3 - (sp3 - d['sigma_res']) / dg3
    dG3_rel = abs(dG3_obs - d['dG_exact']) / (abs(d['dG_exact']) + 1e-12)
    assert d['power_res'] < 1e-12 and vw_err < 1e-12 and dG3_rel < 1e-5

    # Verify Eq. (66) force+torque transmission AND individual 3D small-s loop slopes Dp/s, Dm/s
    ii, jj, rv, r, delta, n, li, lj, en, et_vec, Rn, Rt = sim._pair_geom_lub()
    K = len(ii); cn, Ct = sim._pair_operators(n, li, lj)
    R_UU = sim._assemble_mat(ii, jj, cn, Ct, Rn, Rt)
    R_UE = np.zeros(6 * sim.N)
    rhs_loc = -(Rn * en)[:, None] * cn - np.einsum('k,ka,kai->ki', Rt, et_vec, Ct)
    for c in range(6):
        np.add.at(R_UE, 6 * ii + c, rhs_loc[:, c])
        np.add.at(R_UE, 6 * jj + c, rhs_loc[:, 6 + c])
    u_rate = spsolve(R_UU, R_UE)
    ur_pair = np.empty((K, 12))
    for c in range(6):
        ur_pair[:, c] = u_rate[6 * ii + c]; ur_pair[:, 6 + c] = u_rate[6 * jj + c]
    vn_r = np.sum(cn * ur_pair, axis=1) + en
    vt_r = np.einsum('kai,ki->ka', Ct, ur_pair) + et_vec
    F_C3 = np.zeros(6 * sim.N)
    Dp3_ex = Dm3_ex = 0.0; n3_neg = 0
    for idx in np.where(delta > 0.0)[0]:
        i3, j3 = int(ii[idx]), int(jj[idx])
        fn_v = sim.k_n * delta[idx]
        ft_v = sim.k_t * sim._project_xi((i3, j3), n[idx])
        ftn = float(np.linalg.norm(ft_v))
        if ftn > sim.mu * fn_v and ftn > 0.0:
            ft_v = ft_v * (sim.mu * fn_v / ftn); ftn = sim.mu * fn_v
        fc_loc = fn_v * cn[idx] - Ct[idx].T @ ft_v
        for c in range(6):
            F_C3[6 * i3 + c] += fc_loc[c]; F_C3[6 * j3 + c] += fc_loc[6 + c]
        if sim.mu * fn_v > 0 and ftn >= sim.mu * fn_v * (1.0 - 1e-10):
            v_par = float(np.dot(ft_v / ftn, vt_r[idx]))
            q_c = sim.k_t * v_par + sim.mu * sim.k_n * vn_r[idx]
            term = (sim.k_t * v_par * v_par + sim.mu * sim.k_n * vn_r[idx] * v_par) / sim.V
            if q_c > 0.0: Dp3_ex += term
            elif q_c < 0.0: Dm3_ex += term; n3_neg += 1
    sHC3_eq66 = -float(np.dot(u_rate, F_C3)) / sim.V
    sHC3_rot = -float(sum(np.dot(u_rate[3 + c::6], F_C3[3 + c::6]) for c in range(3))) / sim.V
    eq66_err3 = abs(sHC3_eq66 - d['sigma_H_from_C'])
    torque_share3 = abs(sHC3_rot) / (abs(sHC3_eq66) + 1e-12)
    assert eq66_err3 < 1e-12, f"3D Eq. 66 mismatch: {eq66_err3}"
    s3 = 1e-7; dtp3s = s3 / gf3
    p3.set_state(st3); p3.step_fast_midpoint(+gf3, dtp3s); p3.step_fast_midpoint(-gf3, dtp3s)
    Dp3_obs = (d['sigma_res'] - p3.solve_instantaneous(0.0)['sigma']) / s3
    p3.set_state(st3); p3.step_fast_midpoint(-gf3, dtp3s); p3.step_fast_midpoint(+gf3, dtp3s)
    Dm3_obs = (p3.solve_instantaneous(0.0)['sigma'] - d['sigma_res']) / s3
    assert abs(Dp3_obs - Dp3_ex) / (abs(Dp3_ex) + 1e-9) < 1e-4
    assert abs(Dm3_obs - Dm3_ex) / (abs(Dm3_ex) + 1e-9) < 1e-3
    print(f"  fresh 3D N=32 phi=0.60: pres={d['power_res']:.2e}, vw_err={vw_err:.2e}, "
          f"eq66_err={eq66_err3:.2e} (torque={100*torque_share3:.1f}%), "
          f"dG_obs={dG3_obs:.6f}, dG_ex={d['dG_exact']:.6f}, dG_rel={dG3_rel:.2e}\n"
          f"    3D small-s loops (s=1e-7): Dp/s={Dp3_obs:.5f} (ex={Dp3_ex:.5f}), "
          f"Dm/s={Dm3_obs:+.5f} (ex={Dm3_ex:+.5f}, n_cone-={n3_neg})")


def check_full_cycles():
    print("\n=== 4. ALL 6 CONVERGED 12-PHASE CYCLES (VW & Raw IK vs Zero-Sliding Baseline) ===")
    tags = ['p75_g20', 'p80_g05', 'p80_mu02', 'p86_om1', 'p86_om01', 'p84_hertz']
    summary = {}
    mean_keys = [
        'vw_sl_sym', 'vw_sl_rw', 'vw_sl_zero',
        'vw_el_sym', 'vw_el_rw', 'vw_el_zero',
        'ik_sl_sym', 'ik_sl_rw', 'ik_sl_zero',
        'ik_el_sym', 'ik_el_rw', 'ik_el_zero',
        'oracle_vw_vs_ik_sl', 'oracle_vw_vs_ik_el', 'oracle_ik_sl_on_sres_el',
        'M_max_t_err', 'dG_rel_rms', 'sym_fit',
    ]
    acc = {k: [] for k in mean_keys}

    dm_nz_tot = dm_pos_tot = dm_neg_tot = 0
    dm_max_ratio = 0.0
    for tag in tags:
        z = np.load(os.path.join(HERE, f'loops_{tag}.npz'))
        sg, Dps, Dms, dGs, sgns, tr, phs, survs = (
            z['s_grid'], z['Dps'], z['Dms'], z['dG0s'], z['sgns'], z['truths'], z['phs'], z['survs']
        )
        dm_s0 = Dms[:, 0] / sg[0]; dp_s0 = Dps[:, 0] / sg[0]
        dm_nz_tot += int(np.sum(np.abs(dm_s0) > 1e-3))
        dm_pos_tot += int(np.sum(dm_s0 > 1e-3))
        dm_neg_tot += int(np.sum(dm_s0 < -1e-3))
        dm_max_ratio = max(dm_max_ratio, float(np.max(np.abs(dm_s0) / (np.abs(dp_s0) + 1e-9))))
        meta = json.loads(str(z['meta_json'])) if 'meta_json' in z else {}
        # truths cols: [sTot, sH, sHpur, s_res, sr_n, sr_stk, sr_sld, sC, sCn, sStk, sSld, dG_ex, nc, nsl, PH, Psl, dU]
        gt_sH, gt_sHp, gt_sr = tr[:, 1], tr[:, 2], tr[:, 3]
        gt_n, gt_stk, gt_sl = tr[:, 4], tr[:, 5], tr[:, 6]
        gt_C, gt_Cn, gt_Cstk, gt_Csld = tr[:, 7], tr[:, 8], tr[:, 9], tr[:, 10]
        gt_el = gt_n + gt_stk
        gt_t = gt_stk + gt_sl
        gt_Cel = gt_Cn + gt_Cstk
        gt_dG = tr[:, 11]
        sHC = gt_sH - gt_sHp

        res_sym = [solve_rjtml_nnls(sg, Dps[i], Dms[i], dGs[i], sgns[i], lam_reg=1e-2, penalty='yield_sym') for i in range(len(sgns))]
        res_rw = [solve_rjtml_nnls(sg, Dps[i], Dms[i], dGs[i], sgns[i], lam_reg=1e-2, penalty='r_weighted') for i in range(len(sgns))]
        sl_sym = np.array([r['sr_sld_hat'] for r in res_sym])
        st_sym = np.array([r['sr_stk_hat'] for r in res_sym])
        n_sym = gt_sr - sl_sym - st_sym
        el_sym = gt_sr - sl_sym
        sl_rw = np.array([r['sr_sld_hat'] for r in res_rw])
        el_rw = gt_sr - sl_rw
        M_max = np.array([sgns[i] * 0.5 * (Dps[i, -1] - Dms[i, -1]) for i in range(len(sgns))])
        n_M = gt_sr - M_max
        fits_sym = float(np.mean([r['rel_fit'] for r in res_sym]))
        lp2_f1 = compute_lp_slide_bounds(sg, Dps[2], Dms[2], dGs[2], sgns[2], rel_tol=0.005, sy_max_fac=1.0)
        lp2_f4 = compute_lp_slide_bounds(sg, Dps[2], Dms[2], dGs[2], sgns[2], rel_tol=0.005, sy_max_fac=4.0)
        surv_min = float(np.nanmin(survs))
        surv_max = float(np.nanmax(survs))

        row = {
            'integrator': meta.get('integrator', 'unknown'),
            'ds_sub': meta.get('ds_sub', None),
            'surv_range': [surv_min, surv_max],
            'sHC_over_sC_rms': rms(sHC) / (rms(gt_C) + 1e-12),
            'sHp_vs_sH_rms': rms(gt_sHp - gt_sH) / (rms(gt_sH) + 1e-12),
            'dG_rel_rms': rms(dGs - gt_dG) / (rms(gt_dG) + 1e-12),
            'dG_corr': float(np.corrcoef(dGs, gt_dG)[0, 1]),
            'M_max_t_corr': float(np.corrcoef(M_max, gt_t)[0, 1]),
            'M_max_t_err': rms(M_max - gt_t) / (rms(gt_t) + 1e-12),
            'n_M_corr': float(np.corrcoef(n_M, gt_n)[0, 1]),
            'n_M_err': rms(n_M - gt_n) / (rms(gt_n) + 1e-12),
            'sym_fit': fits_sym,
            # Virtual-work targets vs zero-sliding baseline (s_res, 0)
            'vw_sl_sym': rms(sl_sym - gt_sl) / (rms(gt_sl) + 1e-12),
            'vw_sl_rw': rms(sl_rw - gt_sl) / (rms(gt_sl) + 1e-12),
            'vw_sl_zero': 1.0,
            'vw_el_sym': rms(el_sym - gt_el) / (rms(gt_el) + 1e-12),
            'vw_el_rw': rms(el_rw - gt_el) / (rms(gt_el) + 1e-12),
            'vw_el_zero': rms(gt_sr - gt_el) / (rms(gt_el) + 1e-12),
            # Raw Irving-Kirkwood contact-force targets vs zero-sliding baseline (s_res, 0)
            'ik_sl_sym': rms(sl_sym - gt_Csld) / (rms(gt_Csld) + 1e-12),
            'ik_sl_rw': rms(sl_rw - gt_Csld) / (rms(gt_Csld) + 1e-12),
            'ik_sl_zero': 1.0,
            'ik_el_sym': rms(el_sym - gt_Cel) / (rms(gt_Cel) + 1e-12),
            'ik_el_rw': rms(el_rw - gt_Cel) / (rms(gt_Cel) + 1e-12),
            'ik_el_zero': rms(gt_sr - gt_Cel) / (rms(gt_Cel) + 1e-12),
            # Oracle diagnostics against raw IK
            'oracle_vw_vs_ik_sl': rms(gt_sl - gt_Csld) / (rms(gt_Csld) + 1e-12),
            'oracle_vw_vs_ik_el': rms(gt_el - gt_Cel) / (rms(gt_Cel) + 1e-12),
            'oracle_ik_sl_on_sres_el': rms((gt_sr - gt_Csld) - gt_Cel) / (rms(gt_Cel) + 1e-12),
            'vw_sl_corr_sym': float(np.corrcoef(sl_sym, gt_sl)[0, 1]),
            'vw_el_corr_sym': float(np.corrcoef(el_sym, gt_el)[0, 1]),
            'sym_n_err': rms(n_sym - gt_n) / (rms(gt_n) + 1e-12),
            'sym_st_err': rms(st_sym - gt_stk) / (rms(gt_stk) + 1e-12),
            'lp_idx2_tol05pct_f1': list(lp2_f1) if lp2_f1 else None,
            'lp_idx2_tol05pct_f4': list(lp2_f4) if lp2_f4 else None,
        }
        for k in mean_keys:
            acc[k].append(row[k])
        summary[tag] = row
        print(
            f"  {tag:>9s} [{row['integrator']}, ds={row['ds_sub']}] surv=[{surv_min:.2f},{surv_max:.2f}] "
            f"sHC/sC={row['sHC_over_sC_rms']:.3f} dG_e={row['dG_rel_rms']:.4f} M_e={row['M_max_t_err']:.3f} (r={row['M_max_t_corr']:.4f}) fit={fits_sym:.4f} "
            f"Dm0/s[idx2]={Dms[2,0]/sg[0]:+.3f}\n"
            f"            VW  sl(sym/rw/0)={row['vw_sl_sym']:.3f}/{row['vw_sl_rw']:.3f}/1.000  el(sym/rw/0)={row['vw_el_sym']:.3f}/{row['vw_el_rw']:.3f}/{row['vw_el_zero']:.3f}\n"
            f"            IK  sl(sym/rw/0)={row['ik_sl_sym']:.3f}/{row['ik_sl_rw']:.3f}/1.000  el(sym/rw/0)={row['ik_el_sym']:.3f}/{row['ik_el_rw']:.3f}/{row['ik_el_zero']:.3f}  "
            f"| oracleVW(sl/el)={row['oracle_vw_vs_ik_sl']:.3f}/{row['oracle_vw_vs_ik_el']:.3f}  sres-sCsld={row['oracle_ik_sl_on_sres_el']:.3f}"
        )

    print(
        f"  6-CYCLE MEANS (72-phase linear Dm0/s census: {dm_nz_tot}/72 nonzero [+{dm_pos_tot}/-{dm_neg_tot}], max|Dm0/Dp0|={dm_max_ratio:.3f}):\n"
        f"    dG_err={np.mean(acc['dG_rel_rms']):.4f}, M(S)_err={np.mean(acc['M_max_t_err']):.3f}, sym_fit={np.mean(acc['sym_fit']):.4f}\n"
        f"    VW  sl(sym/rw/0)={np.mean(acc['vw_sl_sym']):.3f}/{np.mean(acc['vw_sl_rw']):.3f}/1.000  "
        f"el(sym/rw/0)={np.mean(acc['vw_el_sym']):.3f}/{np.mean(acc['vw_el_rw']):.3f}/{np.mean(acc['vw_el_zero']):.3f}\n"
        f"    IK  sl(sym/rw/0)={np.mean(acc['ik_sl_sym']):.3f}/{np.mean(acc['ik_sl_rw']):.3f}/1.000  "
        f"el(sym/rw/0)={np.mean(acc['ik_el_sym']):.3f}/{np.mean(acc['ik_el_rw']):.3f}/{np.mean(acc['ik_el_zero']):.3f}\n"
        f"    Oracles vs IK: exactVW(sl/el)={np.mean(acc['oracle_vw_vs_ik_sl']):.3f}/{np.mean(acc['oracle_vw_vs_ik_el']):.3f}, "
        f"exact_sres-sCsld_el={np.mean(acc['oracle_ik_sl_on_sres_el']):.3f}"
    )
    return summary


def check_delta_r_vw_ik():
    print("\n=== 5. LUBRICATION ROUGHNESS SCALING OF VW/IK AMPLIFICATION (N=64) ===")
    for phi, om in [(0.80, 0.1), (0.86, 1.0)]:
        for dr in [1e-1, 1e-2, 1e-3]:
            sim = FastSuspension2D(N=64, phi=phi, mu=0.5, k_n=1000.0, delta_r=dr, seed=42)
            g0 = 0.05; n_steps = 80; dt = (2.0 * np.pi / om) / n_steps
            for k in range(n_steps + n_steps // 6):
                sim.step(g0 * om * np.cos(om * (k + 0.5) * dt), dt)
            gd = g0 * om * np.cos(om * (n_steps + n_steps // 6) * dt)
            d = sim.solve_instantaneous(gd, return_details=True)
            r_n = d['sr_n'] / (d['sigma_C_n'] + 1e-12)
            r_stk = d['sr_stk'] / (d['sigma_C_t_stick'] + 1e-12)
            r_sld = d['sr_sld'] / (d['sigma_C_t_slide'] + 1e-12)
            print(f"  phi={phi:.2f} delta_r={dr:.0e}: sHC/sC={d['sigma_H_from_C']/(d['sigma_C']+1e-12):+.3f} "
                  f"| sr_n/sCn={r_n:.3f}, sr_stk/sCstk={r_stk:.3f}, sr_sld/sCsld={r_sld:.3f}")


def check_substep_convergence_json():
    print("\n=== 6. SUBSTEP CONVERGENCE AUDIT (conv_loops_substep.json) ===")
    p = os.path.join(HERE, 'conv_loops_substep.json')
    d = json.load(open(p))
    for tag, rec in d.items():
        runs = {(r['integrator'], r['ds_sub']): r for r in rec['runs']}
        m15 = runs[('midpoint', 1.5e-3)]
        m075 = runs[('midpoint', 7.5e-4)]
        e30 = runs[('euler', 3.0e-3)]
        rel_M = abs(m15['M_max'] - m075['M_max']) / (abs(m075['M_max']) + 1e-12)
        rel_sym = abs(m15['sl_sym'] - m075['sl_sym']) / (abs(m075['sl_sym']) + 1e-12)
        assert rel_M < 1e-3 and rel_sym < 1e-3, f"midpoint convergence check failed on {tag}: {rel_M}, {rel_sym}"
        assert m15['max_return_disp_Lm'] < 2e-5 and abs(m15['spurious_d_sr_n_Lm']) < 2e-4
        print(f"  {tag:>9s}: mid(1.5e-3 vs 7.5e-4) rel_M={rel_M:.2e}, rel_sym={rel_sym:.2e}, "
              f"|dx|={m15['max_return_disp_Lm']:.2e} (Euler 3e-3: {e30['max_return_disp_Lm']:.2e}), "
              f"d_sr_n={m15['spurious_d_sr_n_Lm']:+.2e} (Euler 3e-3: {e30['spurious_d_sr_n_Lm']:+.2e})")


def check_alternative_protocols_and_dissipation():
    print("\n=== 7. ALTERNATIVE PROTOCOLS, QUADRATURE-INVARIANT NNLS & CYCLE DISSIPATION ===")
    tags = ['p75_g20', 'p80_g05', 'p80_mu02', 'p86_om1', 'p86_om01', 'p84_hertz']
    # 7a. Quadrature-weighted (discretization-invariant) NNLS check
    for rmax, nr in [(0.90, 9), (0.98, 15)]:
        vws, iks = [], []
        for tag in tags:
            z = np.load(os.path.join(HERE, f'loops_{tag}.npz'))
            sg, Dps, Dms, dGs, sgns, tr = z['s_grid'], z['Dps'], z['Dms'], z['dG0s'], z['sgns'], z['truths']
            sl = np.array([
                solve_rjtml_nnls(sg, Dps[i], Dms[i], dGs[i], sgns[i],
                                 r_max=rmax, n_r=nr, n_sy=20, sy_max_fac=1.0,
                                 row_floor_frac=1e-3, quad_weight=True)['sr_sld_hat']
                for i in range(12)
            ])
            vws.append(rms(sl - tr[:, 6]) / rms(tr[:, 6]))
            iks.append(rms(sl - tr[:, 10]) / rms(tr[:, 10]))
        print(f"  quad-weighted NNLS (r_max={rmax:.2f}, n_r={nr:2d}): 6-cycle mean VW_sl={np.mean(vws):.3f}, IK_sl={np.mean(iks):.3f}")

    # 7b. Cycle-integrated Pythagorean dissipation split P_H = P_H^pure + P_H^recoil
    params = {'p75_g20': (0.20, 0.5), 'p80_g05': (0.05, 0.1), 'p80_mu02': (0.20, 0.1),
              'p86_om1': (0.05, 1.0), 'p86_om01': (0.05, 0.1), 'p84_hertz': (0.05, 0.1)}
    for tag in ['p80_g05', 'p86_om01', 'p84_hertz']:
        z = np.load(os.path.join(HERE, f'loops_{tag}.npz'))
        tr, phs = z['truths'], z['phs']
        g0, om = params[tag]
        dt_ph = (2.0 * np.pi / om) / 12.0
        gdot = np.array([0.0 if m in (3, 9) else g0 * om * np.cos(phs[m] * np.pi) for m in range(12)])
        W_Hpur = float(np.sum(tr[:, 2] * gdot) * dt_ph)
        W_Hrec = float(np.sum(tr[:, 14] - tr[:, 2] * gdot) * dt_ph)
        W_Psl = float(np.sum(tr[:, 15]) * dt_ph)
        W_sCsld = float(np.sum(tr[:, 10] * gdot) * dt_ph)
        assert float(np.min(tr[:, 14] - tr[:, 2] * gdot)) >= -1e-12
        print(f"  cycle dissipation {tag:>9s}: W_Hrec/W_H={W_Hrec/(W_Hpur+W_Hrec):.2f}, W_sCsld/W_Psl={W_sCsld/W_Psl:.2f} (W_Psl={W_Psl:.4f}, W_sCsld={W_sCsld:.4f})")

    # 7c. Zero-stress recovery (sigma=0) & quasi-static elastic-mode VW (N=64)
    for tag, phi, om in [('p80_g05', 0.80, 0.1), ('p86_om1', 0.86, 1.0), ('p86_om01', 0.86, 0.1)]:
        sim = FastSuspension2D(N=64, phi=phi, mu=0.5, k_n=1000.0, delta_r=1e-2, seed=42)
        g0 = 0.05; n_steps = 80; dt = (2.0 * np.pi / om) / n_steps
        for k in range(n_steps + n_steps // 6):
            sim.step(g0 * om * np.cos(om * (k + 0.5) * dt), dt)
        gd = g0 * om * np.cos(om * (n_steps + n_steps // 6) * dt)
        st = sim.copy_state()
        d = sim.solve_instantaneous(gd, return_details=True)
        dg = 1e-8; gf = 1e6 * sim.k_n
        p = sim.clone(); p.set_state(st); p.step_fast(-gf, dg / gf)
        Gm = (d['sigma_res'] - p.solve_instantaneous(0.0)['sigma']) / dg

        # Zero-stress recovery hold sigma(t') = 0
        q = sim.clone(); q.set_state(st)
        g_rec = 0.0; E_H = 0.0; E_sl = 0.0
        for dtr in [1e-4]*10 + [5e-4]*10 + [2e-3]*15 + [1e-2]*20 + [5e-2]*20 + [0.2]*20:
            dq = q.solve_instantaneous(0.0, return_details=True)
            gd_r = -dq['sigma_res'] / dq['eta_H_pure']
            dq2 = q.solve_instantaneous(gd_r, return_details=False)
            E_H += dq2['P_H'] * dtr; E_sl += dq2['P_slide'] * dtr
            q.step(gd_r, dtr); g_rec += -gd_r * dtr
        s_res_end = q.solve_instantaneous(0.0)['sigma']

        # Elastic-mode virtual work u_el = K^{-1} f_aff
        ii, jj, dx, dy, r, delta, nx, ny, tx, ty, li, lj, en, et, Rn, Rt = sim._pair_geom_and_lub()
        act = delta > 0.0
        ia, ja, nxa, nya, txa, tya, lia, lja, ena, eta, da = (
            ii[act], jj[act], nx[act], ny[act], tx[act], ty[act], li[act], lj[act], en[act], et[act], delta[act]
        )
        fna, kna, kta = sim._normal_force_and_stiff(da)
        xia = sim._get_xi_arr(ia, ja, da)
        fta = np.clip(kta * xia, -sim.mu * fna, sim.mu * fna)
        K_mat = sim._build_sparse(ia, ja, nxa, nya, txa, tya, lia, lja, kna, kta)
        rhs = np.zeros(3 * sim.N)
        rx = -(kna * ena * nxa + kta * eta * txa); ry = -(kna * ena * nya + kta * eta * tya)
        np.add.at(rhs, 3*ia, -rx); np.add.at(rhs, 3*ia+1, -ry); np.add.at(rhs, 3*ia+2, kta * eta * lia)
        np.add.at(rhs, 3*ja,  rx); np.add.at(rhs, 3*ja+1,  ry); np.add.at(rhs, 3*ja+2, kta * eta * lja)
        u_el = spsolve(K_mat, rhs)
        uvx, uvy, uw = u_el[0::3], u_el[1::3], u_el[2::3]
        vt_e = (uvx[ja]-uvx[ia])*txa + (uvy[ja]-uvy[ia])*tya - (lia*uw[ia]+lja*uw[ja]) + eta
        ui = d['u']; ivx, ivy, iw = ui[0::3], ui[1::3], ui[2::3]
        vn_i = (ivx[ja]-ivx[ia])*nxa + (ivy[ja]-ivy[ia])*nya + ena*gd
        vt_i = (ivx[ja]-ivx[ia])*txa + (ivy[ja]-ivy[ia])*tya - (lia*iw[ia]+lja*iw[ja]) + eta*gd
        at_c = np.abs(fta) >= sim.mu * fna * (1.0 - 1e-10)
        sl_m = at_c & (fta * (vt_i - np.where(fta >= 0, 1.0, -1.0) * sim.mu * kna * (-vn_i) / kta) > 0.0)
        evw_sld = float(np.sum(vt_e[sl_m] * fta[sl_m])) / sim.A
        sCel = d['sigma_C_n'] + d['sigma_C_t_stick']
        print(f"  alt-proto {tag:>8s} (N=64): sigma=0 Gm*g_rec={Gm*g_rec:.3f} vs sCel={sCel:.3f} (s_res_end={s_res_end:.4f}, E_H/E_sl={E_H/(E_sl+1e-12):.1f}) "
              f"| elastic-VW sld/sCsld={evw_sld/(d['sigma_C_t_slide']+1e-12):.2f}x")

    # 7d. Stokes-drag-only (include_lub=False) control ablation audit
    ab_p = os.path.join(HERE, 'ablation_nolub.json')
    if os.path.exists(ab_p):
        ab = json.load(open(ab_p))
        for tag, r in ab.items():
            assert r['max_vw_ik_diff'] < 1e-12
            print(f"  nolub-ablation {tag}: max|VW-IK|={r['max_vw_ik_diff']:.2e}, "
                  f"sl(sym/rw/0)={r['sl_sym_err']:.3f}/{r['sl_rw_err']:.3f}/1.000, "
                  f"el(sym/rw/0)={r['el_sym_err']:.3f}/{r['el_rw_err']:.3f}/{r['el_zero_err']:.3f}")


def main():
    print("=== 1. SYNTHETIC ANALYTICAL CHECKS & NON-IDENTIFIABILITY CERTIFICATES ===")
    syn = run_synthetic_checks()
    for lbl in ['State_A', 'State_B']:
        r = syn['state_AB'][lbl]
        print(f"  {lbl}: sC={r['sigma_C']} G+={r['G_plus']} G-={r['G_minus']} "
              f"true_sl={r['true_slide']} knee_sl={r['knee_recovered_slide']:.4f} nnls_sl={r['nnls']['sr_sld_hat']:.4f}")
    s100 = syn['slider_100']
    print(f"  100-slider: true_sl={s100['true_slide']:.4f} r>=.95={s100['true_r95']:.4f} "
          f"true_t={s100['true_tot_t']:.4f} M_max={s100['M_max']:.4f} "
          f"sym_sl={s100['nnls_yield_sym']['sr_sld_hat']:.4f} rw_sl={s100['nnls_r_weighted']['sr_sld_hat']:.4f}")
    rik = syn['raw_ik_nonidentifiability']
    assert rik['eta_bg_1'] > 0 and rik['eta_bg_2'] > 0 and rik['min_fn_1'] > 0 and rik['min_fn_2'] > 0
    assert rik['max_sigma_diff'] < 1e-12 and rik['sC_ratio_max_err'] < 1e-12
    print(f"  2-particle raw-IK non-identifiability (Thm 3b): max|sigma1-sigma2|={rik['max_sigma_diff']:.2e}, "
          f"sC2/sC1={rik['sC2_t0']/rik['sC1_t0']:.4f} (min fn1={rik['min_fn_1']:.3f}>0, min fn2={rik['min_fn_2']:.3f}>0)")
    svw = syn['static_vw_vs_ik']
    orth_hi = svw['orthogonal_90deg'][-1]
    orth_int = svw['orthogonal_interior_fnB2']
    orth_rot = svw['orthogonal_rot90_pos_sC']
    orth_zero = svw['orthogonal_mu1_zero_sC']
    eq_hi = svw['equilateral_120deg'][-1]
    hc_hi = svw['honeycomb_2free']
    for rec in svw['orthogonal_90deg'] + [orth_int, orth_rot, orth_zero] + svw['equilateral_120deg'] + [hc_hi]:
        assert rec['F_C_norm'] < 1e-14 and rec['tau_C_abs'] < 1e-14
        assert rec['min_fn'] > 0.0 and rec['coul_margin'] >= -1e-14
        assert abs(rec['s_res'] - rec['sC']) < 1e-14 and rec['ana_err'] < 1e-14
    print(f"  3-contact Coulomb-admissible static VW-vs-IK (Thm 3c, mu={svw['mu']}, F_C=0, tau_C=0, R_n=1000):\n"
          f"    orthogonal 90 deg (f_nB={svw['f_nB']:.1f}, cone): sC=s_res={orth_hi['sC']:+.4f}, "
          f"IK=(n={orth_hi['sCn']:+.4f}, t={orth_hi['sCt']:+.4f}) -> "
          f"VW=(n={orth_hi['sr_n']:+.4f} [{100*orth_hi['sr_n']/orth_hi['sC']:+.1f}%], "
          f"t={orth_hi['sr_t']:+.4f} [{100*orth_hi['sr_t']/orth_hi['sC']:+.1f}%])\n"
          f"    orthogonal interior (f_nB=2.0, margin={orth_int['coul_margin']:.2f}): sC={orth_int['sC']:+.4f} -> "
          f"VW=(n={orth_int['sr_n']:+.4f}, t={orth_int['sr_t']:+.4f}); "
          f"rot90 (sC={orth_rot['sC']:+.4f}) -> VW=({orth_rot['sr_n']:+.4f}, {orth_rot['sr_t']:+.4f}); "
          f"mu=1 (sC={orth_zero['sC']:+.4f}) -> VW=({orth_zero['sr_n']:+.4f}, {orth_zero['sr_t']:+.4f})\n"
          f"    equilateral 120 deg: sC=s_res={eq_hi['sC']:+.4f}, "
          f"IK=({100*eq_hi['sCn']/eq_hi['sC']:.1f}% n, {100*eq_hi['sCt']/eq_hi['sC']:.1f}% t) -> "
          f"VW=({100*eq_hi['sr_n']/eq_hi['sC']:.2f}% n, {100*eq_hi['sr_t']/eq_hi['sC']:.2f}% t)\n"
          f"    2-particle free honeycomb: sC=s_res={hc_hi['sC']:+.4f}, "
          f"VW=({100*hc_hi['sr_n']/hc_hi['sC']:.2f}% n, {100*hc_hi['sr_t']/hc_hi['sC']:.2f}% t)")

    check_fresh_2d()
    check_fresh_3d()
    check_full_cycles()
    check_delta_r_vw_ik()
    check_substep_convergence_json()
    check_alternative_protocols_and_dissipation()

    for fn in ['conv_part1.json', 'conv_part2.json']:
        p = os.path.join(HERE, fn)
        if os.path.exists(p):
            d = json.load(open(p))
            print(f"\nLoaded {fn}: keys={list(d.keys())}")
    print("\nALL REPRODUCTION CHECKS PASSED.")


if __name__ == '__main__':
    main()
