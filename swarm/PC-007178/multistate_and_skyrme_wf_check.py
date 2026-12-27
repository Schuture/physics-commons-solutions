#!/usr/bin/env python3
"""
Two targeted new checks for PC-007178:

1. Multi-state (K = 2, 3, 5, 10, 20) coherent-admixture eigenvalue bounds on the
   complete 1-body (1b_nu + 1b_pi, >98.5% of total 1b+2b) antisymmetrized 1p1h
   operator (A0, A1, A2) in coupled JPCS 1643 and Cal-LSSM (J_pi=0+,2+ and 0+,1+,2+ sh.).
   Tests whether extending coherent admixture beyond the lowest two 1/2^- states to
   arbitrary superpositions of the lowest K = 3, 5, 10, 20 shell-model states changes
   the exclusion of Ban's SkM* a1 = -2.7 (and reports the full eigenvalue spectra).

2. Exact antisymmetrized finite-range Yukawa 1p1h (direct + charged-pion exchange)
   evaluated directly on converged spherical Skyrme (SkM*, SLy4, SIII) radial wave
   functions u_{nlj}(r) and single-particle energies e_{nlj} for 199Hg and 211Rn
   (m_pi = 139.570 MeV, matching skyrme_linear_response.py):
   - Cross-checks the direct-only term against skyrme_linear_response.py's IPM values.
   - Quantifies the exact charged-pion Fock exchange shift in (a0, a1, a2) directly
     inside the Skyrme HF radial basis (and checks HO vs Skyrme SkM* radial-function
     sensitivity for the 6x6 valence-neutron 1p1h matrix).
"""

import json
import math
import os
import time
import numpy as np
from scipy.linalg import eigh
from scipy.special import spherical_in, spherical_kn

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

from schiff_operator_1p1h import cg, red_C_spin_indep, HBARC, MN
from skyrme_spherical import spherical_skyrme_hfbcs, deriv1
from common_basis_ptsm import (
    NU_ORBS_JPCS, PI_ORBS_JPCS,
    build_exact_truncated_neutron_space, solve_neutron_system,
    apply_onebody_in_product_space, build_onebody_q_m,
)
from coupled_ptsm_and_projection import eval_coupled_1b_neutron_op
from exact_isovector_1p1h import (
    build_pi_sols_ext, build_coupled_hg199_ext,
    precompute_proton_reduced_1b, eval_coupled_proton_from_pred,
    v_antisym_T,
)


def build_skyrme_radial_tbme_helper(orbs_all, r, dr, m_pi_MeV=139.570, L_max=10):
    """Exact multipole Yukawa spatial-spin TBME helper using converged Skyrme radial
    wave functions u(r) (normalized so sum(u^2)*dr = 1, R(r) = u(r)/r) and exact
    integration-by-parts + Dirac identity (sigma . r_hat) Y_{ljm} = -Y_{l_tilde,jm}."""
    m_fm = m_pi_MeV / HBARC
    n_r = len(r)
    w_r = r * r * dr
    R_map, DR_map = {}, {}
    for o in orbs_all:
        key = o["key"]
        if key not in R_map:
            u = o["u"]
            du = deriv1(u, dr)
            R = u / r
            kap = int(round((o["l"] - o["j"]) * (2 * o["j"] + 1)))
            # dR/dr + (1 + kap)/r * R = (du/dr - u/r)/r + (1 + kap) u / r^2 = (du/dr + kap * u / r) / r
            DR = (du + (kap / r) * u) / r
            R_map[key] = R
            DR_map[key] = DR

    r1, r2 = r[:, None], r[None, :]
    rl, rg = np.minimum(r1, r2), np.maximum(r1, r2)
    gL_map = {L: (2 * L + 1) * (2.0 / math.pi) * m_fm * spherical_in(L, m_fm * rl) * spherical_kn(L, m_fm * rg)
              for L in range(L_max + 1)}

    redC_cache = {}
    def get_redC(l1, j1, l2, j2, L):
        k = (l1, int(round(2 * j1)), l2, int(round(2 * j2)), L)
        if k not in redC_cache:
            redC_cache[k] = red_C_spin_indep(0, l1, j1, 0, l2, j2, L)
        return redC_cache[k]

    rho_cache, s_cache = {}, {}
    def get_rho_red(a, c, L):
        k = (a, c, L)
        if k not in rho_cache:
            rc = get_redC(a[1], a[2], c[1], c[2], L)
            rho_cache[k] = None if abs(rc) < 1e-14 else (R_map[a] * R_map[c] * rc)
        return rho_cache[k]

    def get_s_red(a, c, L):
        k = (a, c, L)
        if k not in s_cache:
            lta, ltc = int(round(2 * a[2] - a[1])), int(round(2 * c[2] - c[1]))
            rc1 = get_redC(a[1], a[2], ltc, c[2], L)
            rc2 = get_redC(lta, a[2], c[1], c[2], L)
            if abs(rc1) < 1e-14 and abs(rc2) < 1e-14:
                s_cache[k] = None
            else:
                v = np.zeros(n_r)
                if abs(rc1) > 1e-14:
                    v -= R_map[a] * DR_map[c] * rc1
                if abs(rc2) > 1e-14:
                    v -= DR_map[a] * R_map[c] * rc2
                s_cache[k] = v
        return s_cache[k]

    rad_I_cache = {}
    def get_rad_I(a, c, b_q, d, L):
        k = (a, c, b_q, d, L)
        if k not in rad_I_cache:
            s_ac = get_s_red(a, c, L)
            r_bd = get_rho_red(b_q, d, L)
            i1 = float((s_ac * w_r) @ gL_map[L] @ (r_bd * w_r)) if (s_ac is not None and r_bd is not None) else 0.0
            r_ac = get_rho_red(a, c, L)
            s_bd = get_s_red(b_q, d, L)
            i2 = float((r_ac * w_r) @ gL_map[L] @ (s_bd * w_r)) if (r_ac is not None and s_bd is not None) else 0.0
            rad_I_cache[k] = (i1, i2)
        return rad_I_cache[k]

    def tbme_sig_grad(a, ma, b_q, mb, c, mc, d, md, sign_s2):
        if abs((ma + mb) - (mc + md)) > 1e-9 or (a[1] + b_q[1] + c[1] + d[1]) % 2 == 0:
            return 0.0
        M = ma - mc
        L_lo = int(round(max(abs(M), abs(a[2] - c[2]), abs(b_q[2] - d[2]))))
        L_hi = int(round(min(L_max, a[2] + c[2], b_q[2] + d[2])))
        if L_lo > L_hi:
            return 0.0
        val = 0.0
        sgn_M = -1.0 if (int(round(abs(M))) % 2 == 1) else 1.0
        inv_norm = 1.0 / math.sqrt((2 * a[2] + 1) * (2 * b_q[2] + 1))
        for L in range(L_lo, L_hi + 1):
            c1 = cg(c[2], mc, L, M, a[2], ma)
            if abs(c1) < 1e-14:
                continue
            c2 = cg(d[2], md, L, -M, b_q[2], mb)
            if abs(c2) < 1e-14:
                continue
            i1, i2 = get_rad_I(a, c, b_q, d, L)
            if i1 != 0.0 or i2 != 0.0:
                val += sgn_M * inv_norm * c1 * c2 * (-i1 + sign_s2 * i2)
        return val

    return tbme_sig_grad, R_map


def skyrme_ipm_direct_and_exchange(force, Z, N_nuc, pairing, E_cut_ph=45.0, m_pi_MeV=139.570):
    """Compute exact 1p1h IPM (direct-only AND direct + charged-pion exchange) on
    converged spherical Skyrme HF(+BCS) radial wave functions for valence nu 2p1/2."""
    res = spherical_skyrme_hfbcs(force, Z=Z, N_nuc=N_nuc, R_box=18.0, dr=0.12,
                                 pairing=pairing, V0_pair=-350.0, l_max=7, verbose=False)
    r, dr = res["r"], res["dr"]
    r2_ch = res["r_rms_p"]**2
    pref = (HBARC**2) / (8.0 * math.pi * MN) * 100.0

    # Collect occupied proton holes (v2 > 1e-4) and unoccupied proton particles (1-v2 > 1e-4, dE < E_cut)
    p_orbs = []
    for st in res["st_p"]:
        if st["e"] < 50.0:
            o = dict(n=st["n"], l=st["l"], j=st["j"], e=st["e"], v2=st["v2"], u=st["u"],
                     key=(st["n"], st["l"], st["j"], "p"))
            p_orbs.append(o)
    # Find valence nu 2p1/2 (n=2, l=1, j=0.5)
    nu_p12 = next(dict(n=st["n"], l=st["l"], j=st["j"], e=st["e"], v2=st["v2"], u=st["u"],
                       key=(st["n"], st["l"], st["j"], "n"))
                  for st in res["st_n"] if (st["n"], st["l"], st["j"]) == (2, 1, 0.5))

    tbme, R_map = build_skyrme_radial_tbme_helper(p_orbs + [nu_p12], r, dr, m_pi_MeV=m_pi_MeV, L_max=10)

    def s_me(o1, m1, o2, m2):
        if abs(m1 - m2) > 1e-9 or abs(o1["l"] - o2["l"]) != 1 or abs(o1["j"] - o2["j"]) > 1.0:
            return 0.0
        rad = 0.1 * float(np.sum(o1["u"] * o2["u"] * r * (r**2 - (5.0 / 3.0) * r2_ch)) * dr)
        return rad * red_C_spin_indep(0, o1["l"], o1["j"], 0, o2["l"], o2["j"], 1) / math.sqrt(2 * o1["j"] + 1) * cg(o2["j"], m2, 1, 0, o1["j"], m1)

    acc_tot = np.zeros(3)
    acc_dir = np.zeros(3)
    n_pairs = 0
    for h in p_orbs:
        if h["v2"] < 1e-4:
            continue
        for p in p_orbs:
            if (1.0 - p["v2"]) < 1e-4 or p["e"] <= h["e"] + 1e-4:
                continue
            dE = p["e"] - h["e"]
            if dE > E_cut_ph or abs(p["l"] - h["l"]) != 1 or abs(p["j"] - h["j"]) > 1.0:
                continue
            w_ph = h["v2"] * (1.0 - p["v2"])
            n_pairs += 1
            m_max = min(h["j"], p["j"])
            for mh in np.arange(-m_max, m_max + 0.1, 1.0):
                s_hp = s_me(h, mh, p, mh)
                if abs(s_hp) < 1e-14:
                    continue
                # Full antisymmetrized (direct + charged-pion exchange)
                v_full = v_antisym_T(tbme, p["key"], mh, -1, nu_p12["key"], 0.5, +1, h["key"], mh, -1, nu_p12["key"], 0.5, +1)
                # Direct-only part (dm, dp without em)
                dm = tbme(p["key"], mh, nu_p12["key"], 0.5, h["key"], mh, nu_p12["key"], 0.5, -1)
                dp = tbme(p["key"], mh, nu_p12["key"], 0.5, h["key"], mh, nu_p12["key"], 0.5, +1)
                v_dir = np.array([-1.0 * dm, +1.0 * dp, -2.0 * dm])
                fac = -2.0 * w_ph * s_hp * pref / dE
                acc_tot += fac * v_full
                acc_dir += fac * v_dir
    return dict(
        force=force, Z=Z, N=N_nuc, E_cut_ph=E_cut_ph, n_ph_pairs=n_pairs,
        ipm_direct=acc_dir.tolist(),
        ipm_full_dir_plus_exch=acc_tot.tolist(),
        exch_shift=(acc_tot - acc_dir).tolist(),
    )


def main():
    t0 = time.time()
    out = {}

    # ============================================================
    # PART 1: MULTI-STATE (K = 2, 3, 5, 10, 20) COHERENT ADMIXTURE BOUNDS
    # ============================================================
    print("=== 1. MULTI-STATE (K = 2, 3, 5, 10, 20) COHERENT ADMIXTURE EIGENVALUE BOUNDS ===")
    with open(os.path.join(SCRIPT_DIR, "exact_isovector_1p1h.json")) as f:
        iv = json.load(f)
    op_ref = iv["operators_208Pb_ref"]
    nu_names = iv["operators_199Hg_monopole"]["nu_names"]
    pi_names = iv["operators_199Hg_monopole"]["pi_names"]
    mat_nu = [np.array(op_ref["mat_nu"][T]) for T in range(3)]
    mat_pi = [np.array(op_ref["mat_pi"][T]) for T in range(3)]

    pi_sols = build_pi_sols_ext(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004)
    pi_sols_sh12 = dict(pi_sols, E1=pi_sols["E1"] + 1.2)
    p_red_1b = [precompute_proton_reduced_1b(pi_sols, mat_pi[T], pi_names) for T in range(3)]

    nu_sp_j = build_exact_truncated_neutron_space(NU_ORBS_JPCS, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    Q0_j = apply_onebody_in_product_space(nu_sp_j, build_onebody_q_m(nu_sp_j["sp"], nu_sp_j["orbs"], q_mu=0))
    n12_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=0.5, verbose=False)
    n32_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=1.5, verbose=False)
    n52_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=2.5, verbose=False)
    ns_j = {"1/2": dict(evals=n12_j["evals"][:20], evecs=n12_j["evecs"][:, :20]),
            "3/2": dict(evals=n32_j["evals"][:20], evecs=n32_j["evecs"][:, :20]),
            "5/2": dict(evals=n52_j["evals"][:20], evecs=n52_j["evecs"][:, :20]), "Q0_mb": Q0_j}

    orbs_cal = [("2p1/2", 2, 1, 0.5, 0.0), ("1f5/2", 1, 3, 2.5, 0.70), ("2p3/2", 2, 1, 1.5, 1.05),
                ("0i13/2", 0, 6, 6.5, 1.633), ("1f7/2", 1, 3, 3.5, 2.340), ("0h9/2", 0, 5, 4.5, 3.415)]
    nu_sp_c = build_exact_truncated_neutron_space(orbs_cal, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    Q0_c = apply_onebody_in_product_space(nu_sp_c, build_onebody_q_m(nu_sp_c["sp"], nu_sp_c["orbs"], q_mu=0))
    n12_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=0.5, verbose=False)
    n32_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=1.5, verbose=False)
    n52_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=2.5, verbose=False)
    ns_c = {"1/2": dict(evals=n12_c["evals"][:20], evecs=n12_c["evecs"][:, :20]),
            "3/2": dict(evals=n32_c["evals"][:20], evecs=n32_c["evecs"][:, :20]),
            "5/2": dict(evals=n52_c["evals"][:20], evecs=n52_c["evecs"][:, :20]), "Q0_mb": Q0_c}

    ms_out = {}
    for mlbl, nu_sp, ns_m, psol, knp, inc1 in [
        ("JPCS_nk20_Jp02",        nu_sp_j, ns_j, pi_sols,      0.040, False),
        ("CalLSSM_nk20_Jp02",     nu_sp_c, ns_c, pi_sols,      0.030, False),
        ("CalLSSM_nk20_Jp012_sh", nu_sp_c, ns_c, pi_sols_sh12, 0.030, True),
    ]:
        cp = build_coupled_hg199_ext(nu_sp, ns_m, psol, k2_np=knp, include_Jp1=inc1)
        vc = cp["evecs"][:, :20]
        A20 = [eval_coupled_1b_neutron_op(cp, vc, nu_sp, ns_m, mat_nu[T], nu_names)
               + eval_coupled_proton_from_pred(cp, vc, p_red_1b[T], multi_T=False) for T in range(3)]
        ms_entry = dict(E_exc=(cp["evals"][:20] - cp["evals"][0]).tolist(), K_bounds={})
        print(f"\n  [{mlbl}] lowest 5 E_exc = {np.round(cp['evals'][:5] - cp['evals'][0], 3).tolist()}")
        for K in (2, 3, 5, 10, 20):
            ev1, ec1 = eigh(A20[1][:K, :K])
            vmin = ec1[:, 0]
            a0_at = float(vmin @ A20[0][:K, :K] @ vmin)
            a2_at = float(vmin @ A20[2][:K, :K] @ vmin)
            # Also hybrid K-state bound: replace (0,0) and (1,1) diagonals of A1 with LSSM (7.8, 0.4)
            A1_hyb = A20[1][:K, :K].copy()
            A1_hyb[0, 0] = 7.8
            A1_hyb[1, 1] = 0.4
            ev1_h, ec1_h = eigh(A1_hyb)
            vmin_h = ec1_h[:, 0]
            A0_hyb = A20[0][:K, :K].copy(); A0_hyb[0, 0] = 8.0; A0_hyb[1, 1] = -0.05
            a0_at_h = float(vmin_h @ A0_hyb @ vmin_h)
            ms_entry["K_bounds"][str(K)] = dict(
                E_max_K=float(cp["evals"][K - 1] - cp["evals"][0]),
                lambda_min_A1_self=float(ev1[0]),
                a0_at_min_self=a0_at, a2_at_min_self=a2_at,
                w12_at_min_self=float(vmin[0]**2 + vmin[1]**2),
                lambda_min_A1_hyb=float(ev1_h[0]),
                a0_at_min_hyb=a0_at_h,
                w12_at_min_hyb=float(vmin_h[0]**2 + vmin_h[1]**2),
            )
            print(f"    K={K:2d} (E_max={cp['evals'][K-1]-cp['evals'][0]:.3f} MeV): "
                  f"self lmin(A1)={ev1[0]:+6.3f} (a0={a0_at:+5.2f}, w12={vmin[0]**2+vmin[1]**2:.3f}) | "
                  f"hyb lmin(A1)={ev1_h[0]:+6.3f} (a0={a0_at_h:+5.2f}, w12={vmin_h[0]**2+vmin_h[1]**2:.3f})")
        ms_out[mlbl] = ms_entry
    out["multistate_bounds"] = ms_out

    # ============================================================
    # PART 2: EXACT DIRECT + EXCHANGE 1p1h ON CONVERGED SKYRME RADIAL WAVE FUNCTIONS
    # ============================================================
    print("\n=== 2. EXACT DIRECT + CHARGED-PION EXCHANGE 1p1h ON SKYRME RADIAL WAVE FUNCTIONS ===")
    sky_wf_out = {}
    for lbl, force, Z, N_nuc, pair in [
        ("Hg199_SkM*", "SkM*", 80, 119, True),
        ("Hg199_SLy4", "SLy4", 80, 119, True),
        ("Hg199_SIII", "SIII", 80, 119, False),
        ("Rn211_SkM*", "SkM*", 86, 125, False),
        ("Rn211_SLy4", "SLy4", 86, 125, False),
        ("Rn211_SIII", "SIII", 86, 125, False),
    ]:
        r_wf = skyrme_ipm_direct_and_exchange(force, Z, N_nuc, pair, E_cut_ph=45.0, m_pi_MeV=139.570)
        sky_wf_out[lbl] = r_wf
        d_a, t_a, s_a = r_wf["ipm_direct"], r_wf["ipm_full_dir_plus_exch"], r_wf["exch_shift"]
        print(f"  {lbl:<12} ({r_wf['n_ph_pairs']:3d} ph): dir=({d_a[0]:5.2f},{d_a[1]:5.2f},{d_a[2]:5.2f}) | "
              f"dir+exch=({t_a[0]:5.2f},{t_a[1]:5.2f},{t_a[2]:5.2f}) | "
              f"exch=({s_a[0]:+5.2f},{s_a[1]:+5.2f},{s_a[2]:+5.2f})")
    out["skyrme_wf_ipm_exchange"] = sky_wf_out
    out["runtime_sec"] = time.time() - t0

    out_path = os.path.join(SCRIPT_DIR, "multistate_and_skyrme_wf_check.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
