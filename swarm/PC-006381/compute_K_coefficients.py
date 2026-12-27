#!/usr/bin/env python3
"""
compute_K_coefficients.py - End-to-end calculation of the light- and strange-quark-mass
response coefficients K_q, K_s, and K_q + K_s (at fixed alpha, running nuclear magnetons
mu_N = e hbar / (2 M_N(X_q, X_s) c)) for 87Rb (I^pi = 3/2-, 1p3/2) and 133Cs (I^pi = 7/2+,
0g7/2), plus the Rb/Cs clock difference K_q(87Rb) - K_q(133Cs).

Combines:
  (a) Modern lattice-QCD / BChPT derivatives of mu_p, mu_n, M_N, g_A, F_pi, m_pi, m_rho
      from nucleon_inputs.json (Djukanovic et al. 2024 [2309.06590], Xiao et al. 2018
      [1803.04251], CalLat 2018 [1805.12130], Mainz 2023 [2303.08741], Hoferichter et al.
      2023 [2305.07045], Berengut et al. 2013 [1301.1738], Flambaum-Wiringa 2009 [0807.4943]).
  (b) Coupled p-n M1 QRPA with chiral-EFT Landau-Migdal (g=0.19, g'=0.72 from
      Holt-Kaiser-Weise 2013 [1304.6350]) + finite-range SRC-regulated OPE/OrhoE kernels
      + BCS pairing + Delta(1232)-hole quenching (m1_rpa.py).
  (c) Exact Racah/Legendre closed-core exchange LO OPE two-body currents (intrinsic +
      Sachs) plus N3LO Delta-isobar 1pi-range central estimate (racah_2bc.py), benchmarked
      against Miyagi et al. 2024 [2311.14383] Table I.
  (d) Correlated Monte Carlo uncertainty propagation (N_MC = 50000) with variance budget,
      full nonlinear cross-check, regulator/model-space/pairing/2p-2h-tensor scans,
      decoupled BCS occupation-rearrangement diagnostic, full-envelope radius-prescription
      uncertainty, Euler scale-invariance verification, and direct audit vs Flambaum-Tedesco
      (2006) [nucl-th/0601050], Dinh et al. (2009) [0903.2090], and Uzan (2025) [2410.07281].
"""

import json
import math
import os
import time
import numpy as np

from racah_2bc import (
    HBARC, M_N_DEFAULT, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT,
    build_ws_spectrum, fill_orbits_and_valence,
    precompute_legendre_kernels, compute_2bc_for_nucleus, compute_delta_2bc_approx,
    MIYAGI_2024_BENCH,
)
import m1_rpa as mr
from m1_rpa import G_P_FREE, G_N_FREE, solve_m1_rpa

M_RHO_DEFAULT = 775.26
M_DELTA_DEFAULT = 1232.0
HERE = os.path.dirname(os.path.abspath(__file__))

# Target definitions: (name, Z, N, is_val_proton, val_label, mu_exp, I_spin, d_khr_dinh09)
# k_hr from Dinh et al. (2009) [0903.2090] Table I (numeric RHF): -0.0096 (87Rb), -0.0242 (133Cs)
TARGETS = [
    ("87Rb",  37, 50, True, "1p3/2", 2.75182,  1.5, -0.0096),
    ("133Cs", 55, 78, True, "0g7/2", 2.582025, 3.5, -0.0242),
]

# Physical-point grid (converged to <0.0006 mu_N vs nr=110, Rmax=15, km=16, nx=44)
R_MAX = 13.5
N_R = 80
K_MAX = 14
N_X = 36


def make_grid(n_r=N_R, r_max=R_MAX):
    r_g = np.linspace(r_max / (n_r + 1), r_max, n_r)
    dr = r_g[1] - r_g[0]
    w_r = np.full_like(r_g, dr)
    return r_g, dr, w_r


def eval_2bc_for_target(Z, N, is_vp, vlab, r_g, dr, w_r,
                        m_pi=M_PI_DEFAULT, f_pi=F_PI_DEFAULT, g_A=G_A_DEFAULT,
                        M_N=M_N_DEFAULT, M_Delta=M_DELTA_DEFAULT,
                        R_scale=1.0, Vso_scale=1.0, V0_scale=1.0, r0_so_scale=1.0,
                        R_reg=0.0, k_max=K_MAX, n_x=N_X,
                        r0_ws=1.27, a_ws=0.67,
                        include_delta_2bc=True, ker=None,
                        use_bcs_occ=False, pair_scale=1.0,
                        fixed_v2_p=None, fixed_v2_n=None):
    """Evaluate LO OPE (intrinsic + Sachs) and N3LO Delta 2BC estimate for one nucleus."""
    if ker is None:
        ker = precompute_legendre_kernels(
            r_g, w_r, k_max, n_x, m_pi, f_pi, g_A, M_N, R_reg=R_reg
        )
    sp_p = build_ws_spectrum(Z, N, True, r_g, dr, l_max=6, n_per_ch=5,
                             R_scale=R_scale, Vso_scale=Vso_scale, V0_scale=V0_scale,
                             r0_so=1.27 * r0_so_scale, m_N=M_N, r0=r0_ws, a_diff=a_ws)
    sp_n = build_ws_spectrum(Z, N, False, r_g, dr, l_max=6, n_per_ch=5,
                             R_scale=R_scale, Vso_scale=Vso_scale, V0_scale=V0_scale,
                             r0_so=1.27 * r0_so_scale, m_N=M_N, r0=r0_ws, a_diff=a_ws)

    if use_bcs_occ:
        A = Z + N
        magic = {2, 8, 20, 28, 50, 82, 126}
        Dp = 0.0 if Z in magic else pair_scale * 12.0 / math.sqrt(A)
        Dn = 0.0 if N in magic else pair_scale * 12.0 / math.sqrt(A)
        if fixed_v2_p is not None:
            v2_p = np.array([fixed_v2_p[s["label"]] if isinstance(fixed_v2_p, dict) else fixed_v2_p[i]
                             for i, s in enumerate(sp_p)])
        else:
            v2_p, _, _, _ = mr.solve_bcs(sp_p, Z, Dp, vlab if is_vp else None)
        if fixed_v2_n is not None:
            v2_n = np.array([fixed_v2_n[s["label"]] if isinstance(fixed_v2_n, dict) else fixed_v2_n[i]
                             for i, s in enumerate(sp_n)])
        else:
            v2_n, _, _, _ = mr.solve_bcs(sp_n, N, Dn, vlab if not is_vp else None)
        p_core = [(s["n"], s["l"], s["j2"], s["u"]) for s, v in zip(sp_p, v2_p) if v > 1e-4]
        p_occ = [float(v) for v in v2_p if v > 1e-4]
        n_core = [(s["n"], s["l"], s["j2"], s["u"]) for s, v in zip(sp_n, v2_n) if v > 1e-4]
        n_occ = [float(v) for v in v2_n if v > 1e-4]
        vst = next(s for s in (sp_p if is_vp else sp_n) if s["label"] == vlab)
        v_tup = (vst["n"], vst["l"], vst["j2"], vst["u"])
    else:
        p_core, p_occ, vp = fill_orbits_and_valence(sp_p, Z, vlab if is_vp else None)
        n_core, n_occ, vn = fill_orbits_and_valence(sp_n, N, vlab if not is_vp else None)
        v_tup = vp if is_vp else vn

    opp_core, opp_occ = (n_core, n_occ) if is_vp else (p_core, p_occ)
    same_core, same_occ = (p_core, p_occ) if is_vp else (n_core, n_occ)
    tau_val = +1 if is_vp else -1

    res = compute_2bc_for_nucleus(v_tup, opp_core, r_g, w_r, ker, k_max,
                                  tau_val=tau_val, core_occs=opp_occ)
    if include_delta_2bc:
        occ_sig = tuple(round(x, 8) for x in opp_occ + same_occ) if use_bcs_occ else ()
        dkey = (Z, N, is_vp, vlab, len(r_g), round(float(r_g[-1]), 6),
                round(float(m_pi), 9), round(float(f_pi), 9), round(float(g_A), 9),
                round(float(M_N), 9), round(float(M_Delta), 9),
                round(float(R_scale), 9), round(float(Vso_scale), 9),
                round(float(V0_scale), 9), round(float(r0_so_scale), 9),
                round(float(R_reg), 9), round(float(r0_ws), 9), round(float(a_ws), 9),
                use_bcs_occ, round(float(pair_scale), 6), occ_sig)
        if dkey not in _D2BC_CACHE:
            _D2BC_CACHE[dkey] = compute_delta_2bc_approx(
                v_tup, opp_core, same_core, r_g, w_r,
                m_pi=m_pi, f_pi=f_pi, g_A=g_A, M_N=M_N, M_Delta=M_Delta,
                R_reg=R_reg, k_max=k_max, n_x=n_x,
                tau_val=tau_val, opp_occs=opp_occ, same_occs=same_occ,
            )["mu_delta_est"]
        res["mu_delta_2bc"] = _D2BC_CACHE[dkey]
    else:
        res["mu_delta_2bc"] = 0.0
    return res


def eval_full_nucleus(cfg, r_g, dr, w_r, ker=None, include_2bc=True,
                      fixed_v2_p=None, fixed_v2_n=None, return_decomp=False):
    """Evaluate total mu = mu_1B + eta_int*mu_int + eta_S*mu_Sachs + eta_D*mu_delta2bc."""
    r1 = solve_m1_rpa(
        cfg["Z"], cfg["N"], cfg["is_vp"], cfg["vlab"], r_g, dr,
        g_tot=cfg["g_tot"], gp_tot=cfg["gp_tot"],
        m_pi=cfg["m_pi"], f_pi=cfg["f_pi"], g_A=cfg["g_A"],
        m_rho=cfg["m_rho"], M_N=cfg["M_N"], M_Delta=cfg["M_Delta"],
        g_p_free=cfg["g_p"], g_n_free=cfg["g_n"],
        g_lp=1.0, g_ln=0.0,
        delta_N_max=cfg["delta_N_max"], pair_scale=cfg["pair_scale"],
        use_finite_range=True, gp_rho_phys=cfg["gp_rho_phys"],
        g_SR_shift=cfg["g_SR_shift"], gp_SR_shift=cfg["gp_SR_shift"],
        delta_hole_gprime_ND=cfg["gp_ND"], include_delta_hole=cfg["include_delta_hole"],
        delta_gl_IV=cfg["delta_gl_IV"], q_s_2p2h=cfg["q_s_2p2h"],
        R_scale=cfg["R_scale"], Vso_scale=cfg["Vso_scale"],
        V0_scale=cfg.get("V0_scale", 1.0), r0_so_scale=cfg.get("r0_so_scale", 1.0),
        c0_scale=cfg.get("c0_scale", 1.0), rho0_scale=cfg.get("rho0_scale", 1.0),
        fixed_v2_p=fixed_v2_p, fixed_v2_n=fixed_v2_n,
        src_mode=cfg["src_mode"], r0_ws=cfg["r0_ws"], a_ws=cfg["a_ws"],
        return_decomp=return_decomp,
    )
    if include_2bc:
        r2 = eval_2bc_for_target(
            cfg["Z"], cfg["N"], cfg["is_vp"], cfg["vlab"], r_g, dr, w_r,
            m_pi=cfg["m_pi"], f_pi=cfg["f_pi"], g_A=cfg["g_A"],
            M_N=cfg["M_N"], M_Delta=cfg["M_Delta"],
            R_scale=cfg["R_scale"], Vso_scale=cfg["Vso_scale"],
            V0_scale=cfg.get("V0_scale", 1.0), r0_so_scale=cfg.get("r0_so_scale", 1.0),
            R_reg=cfg["R_reg"], r0_ws=cfg["r0_ws"], a_ws=cfg["a_ws"],
            include_delta_2bc=cfg["include_delta_2bc"], ker=ker,
            use_bcs_occ=cfg.get("use_bcs_occ_2bc", False),
            pair_scale=cfg["pair_scale"],
            fixed_v2_p=fixed_v2_p, fixed_v2_n=fixed_v2_n,
        )
    else:
        r2 = {"mu_int": 0.0, "mu_sachs": 0.0, "mu_2b": 0.0, "mu_delta_2bc": 0.0}

    mu_2b_eff = (cfg["eta_int"] * r2["mu_int"]
                 + cfg["eta_S"] * r2["mu_sachs"]
                 + cfg["eta_D2b"] * r2["mu_delta_2bc"])
    mu_tot = r1["mu_1b"] + mu_2b_eff
    return {
        "mu_tot": mu_tot,
        "mu_1b": r1["mu_1b"],
        "mu_2b_eff": mu_2b_eff,
        "mu_int_eff": cfg["eta_int"] * r2["mu_int"],
        "mu_S_eff": cfg["eta_S"] * r2["mu_sachs"],
        "mu_D2b_eff": cfg["eta_D2b"] * r2["mu_delta_2bc"],
        "mu_int_bare": r2["mu_int"],
        "mu_S_bare": r2["mu_sachs"],
        "mu_D2b_bare": r2["mu_delta_2bc"],
        "r1": r1,
    }


def base_cfg(name, Z, N, is_vp, vlab, **overrides):
    cfg = dict(
        name=name, Z=Z, N=N, is_vp=is_vp, vlab=vlab,
        g_tot=0.19, gp_tot=0.72, gp_rho_phys=0.30,
        g_SR_shift=0.0, gp_SR_shift=0.0,
        m_pi=M_PI_DEFAULT, f_pi=F_PI_DEFAULT, g_A=G_A_DEFAULT,
        m_rho=M_RHO_DEFAULT, M_N=M_N_DEFAULT, M_Delta=M_DELTA_DEFAULT,
        g_p=G_P_FREE, g_n=G_N_FREE,
        delta_N_max=2, pair_scale=1.0,
        gp_ND=0.50, include_delta_hole=True,
        delta_gl_IV=0.0, q_s_2p2h=1.0,
        R_scale=1.0, Vso_scale=1.0, src_mode="DE",
        r0_ws=1.27, a_ws=0.67,
        R_reg=0.0, include_delta_2bc=True,
        eta_int=1.0, eta_S=1.0, eta_D2b=1.0,
        use_bcs_occ_2bc=False,
    )
    cfg.update(overrides)
    return cfg


def calibrate_gp(cfg, mu_exp, r_g, dr, w_r, ker):
    """Find gp_tot (within [0.40, 1.30]) matching mu_tot == mu_exp via bisection/secant."""
    from scipy.optimize import brentq

    def f(gp):
        c = dict(cfg, gp_tot=gp)
        return eval_full_nucleus(c, r_g, dr, w_r, ker=ker)["mu_tot"] - mu_exp

    f_lo, f_hi = f(0.35), f(1.35)
    if f_lo * f_hi > 0:
        return cfg["gp_tot"], False
    return float(brentq(f, 0.35, 1.35, xtol=1e-5)), True


_KER_CACHE = {}
_D2BC_CACHE = {}


def get_ker(r_g, w_r, m_pi, f_pi, g_A, M_N, R_reg, k_max=K_MAX, n_x=N_X):
    key = (len(r_g), round(float(r_g[-1]), 6), k_max, n_x,
           round(float(m_pi), 10), round(float(f_pi), 10),
           round(float(g_A), 10), round(float(M_N), 10), round(float(R_reg), 10))
    if key not in _KER_CACHE:
        _KER_CACHE[key] = precompute_legendre_kernels(
            r_g, w_r, k_max, n_x, m_pi, f_pi, g_A, M_N, R_reg=R_reg
        )
    return _KER_CACHE[key]


def compute_jacobian(cfg, r_g, dr, w_r, eps=1e-3, fix_v2=True,
                     radius_mode="homothetic_fixed_dEls"):
    """
    Compute exact dimensionless derivatives d ln mu_tot / d ln theta_i by central
    finite differences for ALL physical parameters entering 1B and 2B operators.

    The BCS occupation freeze (fix_v2) and the nuclear-radius scaling prescription
    (radius_mode) are strictly decoupled:
      - When fix_v2=True (default): BCS occupations v_k^2 (label-keyed dict) are
        held fixed during R_scale, Vso_scale, and M_N derivatives.
      - When fix_v2=False: BCS occupations v_k^2 are recomputed self-consistently
        at each perturbed spectrum while retaining the full radius_mode scaling.
      - r0_so_scale is kept at 1.0 so R_so = r0_so * A^{1/3} * R_scale scales
        ONCE with R_scale.
      - radius_mode controls (V0_scale, a_ws, Vso_scale, c0_scale, rho0_scale)
        during R_scale variations:
          * "homothetic_fixed_dEls" (primary): a_ws ~ R, V0 ~ R^-2, Vso ~ R^+4,
            C0 ~ R, rho0 ~ R^-3 -> keeps dln(dE_ls)/dlnR ~ 0 so K_so^q is not
            double-counted.
          * "fixed_aws_V0fix_Vso2": a_ws fixed, V0 fixed, Vso ~ R^+2, C0 ~ R,
            rho0 ~ R^-3 (dln(dE_ls)/dlnR: Rb -0.13/-0.07, Cs -0.91/-0.36).
          * "homothetic_Vso2": a_ws ~ R, V0 ~ R^-2, Vso ~ R^+2, C0 ~ R,
            rho0 ~ R^-3 (dln(dE_ls)/dlnR ~ -2.0, fixed dE_ls/dE_maj).
          * "fixed_aws_V0fix_Vso4": a_ws fixed, V0 fixed, Vso ~ R^+4 (checks
            pure a_ws/V0 sensitivity).
    """
    ker0 = get_ker(r_g, w_r, cfg["m_pi"], cfg["f_pi"], cfg["g_A"], cfg["M_N"], cfg["R_reg"])
    base = eval_full_nucleus(cfg, r_g, dr, w_r, ker=ker0, return_decomp=True)
    mu0 = base["mu_tot"]
    v2p0 = base["r1"]["v2_p"] if fix_v2 else None
    v2n0 = base["r1"]["v2_n"] if fix_v2 else None

    def d_eval(cp, cm, kp=ker0, km=ker0, fv2p=v2p0, fv2n=v2n0):
        rp = eval_full_nucleus(cp, r_g, dr, w_r, ker=kp, fixed_v2_p=fv2p, fixed_v2_n=fv2n)
        rm = eval_full_nucleus(cm, r_g, dr, w_r, ker=km, fixed_v2_p=fv2p, fixed_v2_n=fv2n)
        d = lambda k: (rp[k] - rm[k]) / (2.0 * eps * mu0)
        return {
            "tot": d("mu_tot"),
            "1b": d("mu_1b"),
            "2b_int": d("mu_int_eff"),
            "2b_S": d("mu_S_eff"),
            "2b_D": d("mu_D2b_eff"),
        }

    # Helper for multiplicative parameter perturbations
    def d_param_mult(key, needs_ker=False, use_fv2=False):
        cp = dict(cfg)
        cm = dict(cfg)
        cp[key] = cfg[key] * math.exp(eps)
        cm[key] = cfg[key] * math.exp(-eps)
        if needs_ker:
            kp = get_ker(r_g, w_r, cp["m_pi"], cp["f_pi"], cp["g_A"], cp["M_N"], cp["R_reg"])
            km = get_ker(r_g, w_r, cm["m_pi"], cm["f_pi"], cm["g_A"], cm["M_N"], cm["R_reg"])
        else:
            kp = km = ker0
        return d_eval(cp, cm, kp, km,
                      fv2p=v2p0 if use_fv2 else None,
                      fv2n=v2n0 if use_fv2 else None)

    def _radius_cfg(lam):
        if radius_mode == "homothetic_fixed_dEls":
            return dict(cfg, R_scale=cfg["R_scale"]*lam, a_ws=cfg["a_ws"]*lam,
                        V0_scale=lam**(-2), r0_so_scale=1.0,
                        Vso_scale=cfg["Vso_scale"]*(lam**4),
                        c0_scale=lam, rho0_scale=lam**(-3))
        elif radius_mode == "fixed_aws_V0fix_Vso2":
            return dict(cfg, R_scale=cfg["R_scale"]*lam, a_ws=cfg["a_ws"],
                        V0_scale=1.0, r0_so_scale=1.0,
                        Vso_scale=cfg["Vso_scale"]*(lam**2),
                        c0_scale=lam, rho0_scale=lam**(-3))
        elif radius_mode == "homothetic_Vso2":
            return dict(cfg, R_scale=cfg["R_scale"]*lam, a_ws=cfg["a_ws"]*lam,
                        V0_scale=lam**(-2), r0_so_scale=1.0,
                        Vso_scale=cfg["Vso_scale"]*(lam**2),
                        c0_scale=lam, rho0_scale=lam**(-3))
        elif radius_mode == "fixed_aws_V0fix_Vso4":
            return dict(cfg, R_scale=cfg["R_scale"]*lam, a_ws=cfg["a_ws"],
                        V0_scale=1.0, r0_so_scale=1.0,
                        Vso_scale=cfg["Vso_scale"]*(lam**4),
                        c0_scale=lam, rho0_scale=lam**(-3))
        else:
            raise ValueError(f"Unknown radius_mode: {radius_mode}")

    def d_radius():
        lam_p, lam_m = math.exp(eps), math.exp(-eps)
        cp = _radius_cfg(lam_p)
        cm = _radius_cfg(lam_m)
        return d_eval(cp, cm, ker0, ker0, fv2p=v2p0, fv2n=v2n0)

    def measure_dln_dEls_dlnR():
        lam_p, lam_m = math.exp(eps), math.exp(-eps)
        cp, cm = _radius_cfg(lam_p), _radius_cfg(lam_m)
        hlab, plab = ("1p3/2", "1p1/2") if cfg["Z"] == 37 else ("0g9/2", "0g7/2")
        out = {}
        for is_p, tag in [(True, "p"), (False, "n")]:
            hl, pl = (hlab, plab) if is_p else (("0g9/2", "0g7/2") if cfg["Z"] == 37 else ("0h11/2", "0h9/2"))
            spp = build_ws_spectrum(cfg["Z"], cfg["N"], is_p, r_g, dr, l_max=6, n_per_ch=5,
                                    R_scale=cp["R_scale"], Vso_scale=cp["Vso_scale"],
                                    V0_scale=cp["V0_scale"], r0_so=1.27, m_N=cfg["M_N"],
                                    r0=cfg["r0_ws"], a_diff=cp["a_ws"])
            spm = build_ws_spectrum(cfg["Z"], cfg["N"], is_p, r_g, dr, l_max=6, n_per_ch=5,
                                    R_scale=cm["R_scale"], Vso_scale=cm["Vso_scale"],
                                    V0_scale=cm["V0_scale"], r0_so=1.27, m_N=cfg["M_N"],
                                    r0=cfg["r0_ws"], a_diff=cm["a_ws"])
            ep = next(s["e"] for s in spp if s["label"] == pl) - next(s["e"] for s in spp if s["label"] == hl)
            em = next(s["e"] for s in spm if s["label"] == pl) - next(s["e"] for s in spm if s["label"] == hl)
            out[tag] = (ep - em) / (2.0 * eps * 0.5 * (ep + em))
        return out

    # Short-range LM shifts: K_gSR = d ln g_SR / d ln X_q -> dg = g_SR * eps
    # Compute reference g_SR, gp_SR values matching m1_rpa.py (exact Fierz signs!)
    _, _, meta_ref = mr.compute_lm_radial_kernel(
        r_g, dr, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, m_rho=M_RHO_DEFAULT,
        include_finite_range=False, src_mode=cfg["src_mode"],
    )
    gp_rho_dir_ref = 1.15 * cfg["gp_rho_phys"]
    gp_rho_fock_ref = -0.15 * cfg["gp_rho_phys"]
    g_rho_fock_ref = -3.0 * gp_rho_fock_ref
    g_SR_ref = cfg["g_tot"] - meta_ref["g_pi_fock"] - g_rho_fock_ref
    gp_SR_ref = cfg["gp_tot"] - meta_ref["gp_pi_dir"] - meta_ref["gp_pi_fock"] - gp_rho_dir_ref - gp_rho_fock_ref

    def d_additive(key, scale):
        if abs(scale) < 1e-12:
            return {"tot": 0.0, "1b": 0.0, "2b_int": 0.0, "2b_S": 0.0, "2b_D": 0.0}
        cp = dict(cfg); cm = dict(cfg)
        cp[key] = cfg[key] + scale * eps
        cm[key] = cfg[key] - scale * eps
        rp = eval_full_nucleus(cp, r_g, dr, w_r, ker=ker0)
        rm = eval_full_nucleus(cm, r_g, dr, w_r, ker=ker0)
        d = lambda k: (rp[k] - rm[k]) / (2.0 * eps * mu0)
        return {"tot": d("mu_tot"), "1b": d("mu_1b"), "2b_int": 0.0, "2b_S": 0.0, "2b_D": 0.0}

    J = {
        "g_p": d_param_mult("g_p"),
        "g_n": d_param_mult("g_n"),
        "m_pi": d_param_mult("m_pi", needs_ker=True),
        "f_pi": d_param_mult("f_pi", needs_ker=True),
        "g_A": d_param_mult("g_A", needs_ker=True),
        "m_rho": d_param_mult("m_rho", needs_ker=False),
        "M_N": d_param_mult("M_N", needs_ker=True, use_fv2=fix_v2),
        "M_Delta": d_param_mult("M_Delta", needs_ker=False),
        "R_scale": d_radius(),
        "Vso_scale": d_param_mult("Vso_scale", needs_ker=False, use_fv2=fix_v2),
        "g_SR": d_additive("g_SR_shift", g_SR_ref),
        "gp_SR": d_additive("gp_SR_shift", gp_SR_ref),
        "delta_gl_IV": d_additive("delta_gl_IV", cfg["delta_gl_IV"]),
    }
    if cfg["R_reg"] > 0.0:
        J["R_reg"] = d_param_mult("R_reg", needs_ker=True)
    else:
        J["R_reg"] = {"tot": 0.0, "1b": 0.0, "2b_int": 0.0, "2b_S": 0.0, "2b_D": 0.0}

    meta_lm = {"g_SR_ref": g_SR_ref, "gp_SR_ref": gp_SR_ref,
               "fix_v2": fix_v2,
               "radius_mode": radius_mode,
               "dln_dEls_dlnR": measure_dln_dEls_dlnR()}
    return base, J, meta_lm


def combine_K(J, K_in, key="tot"):
    """Compute total K = sum_i J[i][key] * K_in[i] and dict of individual contributions."""
    parts = {k: J[k][key] * K_in[k] for k in K_in}
    return sum(parts.values()), parts


def euler_scale_check(cfg, r_g, dr, w_r):
    """
    Verify exact dimensionless scale invariance of g_N = mu/mu_N:
    Multiply all dimensionful masses/energies (M_N, m_pi, f_pi, m_rho, M_Delta, V0, kF)
    by lam, divide all lengths (r_grid, dr, R_ws, a_ws, R_reg, SRC) by lam.
    In m1_rpa.py, C0_LM and SRC (1.1 fm^-2) are hardcoded, so we test 2BC exactly!
    """
    eps = 1e-3
    lam = math.exp(eps)
    # 2BC exact scaling (with R_reg = 1.0 fm to test regulator scaling too!)
    r_g_s = r_g / lam
    dr_s = dr / lam
    w_r_s = w_r / lam
    ker0 = precompute_legendre_kernels(
        r_g, w_r, K_MAX, N_X, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, M_N_DEFAULT, R_reg=1.0
    )
    ker_s = precompute_legendre_kernels(
        r_g_s, w_r_s, K_MAX, N_X, M_PI_DEFAULT * lam, F_PI_DEFAULT * lam, G_A_DEFAULT, M_N_DEFAULT * lam, R_reg=1.0 / lam
    )
    b0 = eval_2bc_for_target(cfg["Z"], cfg["N"], cfg["is_vp"], cfg["vlab"], r_g, dr, w_r,
                             m_pi=M_PI_DEFAULT, f_pi=F_PI_DEFAULT, g_A=G_A_DEFAULT,
                             M_N=M_N_DEFAULT, M_Delta=M_DELTA_DEFAULT, R_reg=1.0, ker=ker0)
    # In build_ws_spectrum, r0_ws, r0_so, and a_ws carry length dimension [fm], so scale them by 1/lam!
    bs = eval_2bc_for_target(cfg["Z"], cfg["N"], cfg["is_vp"], cfg["vlab"], r_g_s, dr_s, w_r_s,
                             m_pi=M_PI_DEFAULT * lam, f_pi=F_PI_DEFAULT * lam, g_A=G_A_DEFAULT,
                             M_N=M_N_DEFAULT * lam, M_Delta=M_DELTA_DEFAULT * lam, R_reg=1.0 / lam,
                             r0_ws=1.27 / lam, a_ws=0.67 / lam, r0_so_scale=1.0 / lam, ker=ker_s)
    return {
        "mu_int_diff": abs(bs["mu_int"] - b0["mu_int"]),
        "mu_sachs_diff": abs(bs["mu_sachs"] - b0["mu_sachs"]),
        "mu_delta_diff": abs(bs["mu_delta_2bc"] - b0["mu_delta_2bc"]),
        "mu_2b_0": b0["mu_2b"],
        "mu_2b_s": bs["mu_2b"],
    }


def main():
    t0 = time.time()
    with open(os.path.join(HERE, "nucleon_inputs.json")) as f:
        nuc = json.load(f)

    r_g, dr, w_r = make_grid()

    # =========================================================================
    # 1. Hadronic & nucleon derivative inputs (with documented uncertainties)
    # =========================================================================
    K_N_q, K_N_q_err = nuc["hadronic"]["K_N_q"]           # +0.0530 +/- 0.0075
    K_N_s, K_N_s_err = nuc["hadronic"]["K_N_s"]           # +0.0305 +/- 0.0099
    K_pi_q, K_pi_q_err = nuc["hadronic"]["K_pi_q"]        # +0.494 +/- 0.013 (1301.1738)
    K_pi_s, K_pi_s_err = nuc["hadronic"]["K_pi_s"]        #  0.00 +/- 0.05
    K_Fpi_q, K_Fpi_q_err = nuc["hadronic"]["K_Fpi_q"]     # +0.060 +/- 0.015 (covers 0.048 & 0.065)
    K_Fpi_s, K_Fpi_s_err = nuc["hadronic"]["K_Fpi_s"]     #  0.00 +/- 0.06
    K_rho_q, _ = nuc["hadronic"]["K_rho_q"]               # +0.058 +/- 0.002 (1301.1738)
    K_rho_q_err = 0.010                                   # widened modestly for scheme spread
    K_rho_s, K_rho_s_err = nuc["hadronic"]["K_rho_s"]     # +0.02 +/- 0.04
    K_gA_q = nuc["hadronic"]["K_gA_q_callat"]["linear_eps"]["K_gA_q"]  # -0.0149
    K_gA_q_err = 0.015                                    # covers quad (-0.007) & poly (-0.033)
    K_gA_s, K_gA_s_err = 0.00, 0.05
    # Delta(1232) mass derivative: sigma_{pi Delta} ~ sigma_{pi N} ~ 45-55 MeV -> K_Delta^q ~ 0.041 +- 0.015
    # Gives K_{Delta_M}^q ~ 0.00 +- 0.05 for M_Delta - M_N = 293 MeV.
    K_Delta_q, K_Delta_q_err = 0.041, 0.015
    K_Delta_s, K_Delta_s_err = 0.025, 0.015
    # Nuclear medium derivatives from Flambaum & Wiringa (2009) PRC 79, 034302 [0807.4943]:
    # Table II gives K_r^q = 0.20 (4He) to 0.34 (3H), avg 0.30; we adopt +0.25 +/- 0.15
    # Sec. III/V gives K_so^q = -0.22 (5He -0.27, 7He -0.16, 9Be -0.22, Walecka -0.20); adopt -0.22 +/- 0.11
    K_R_q, K_R_q_err = 0.25, 0.15
    K_R_s, K_R_s_err = 0.00, 0.05
    K_Vso_q, K_Vso_q_err = -0.22, 0.11
    K_Vso_s, K_Vso_s_err = 0.00, 0.05
    # Short-range Landau-Migdal contact parameters (Lambda_QCD scale): 0.0 +/- 0.10
    K_gSR_q, K_gSR_q_err = 0.00, 0.10
    K_gpSR_q, K_gpSR_q_err = 0.00, 0.10
    K_gSR_s, K_gSR_s_err = 0.00, 0.05
    K_gpSR_s, K_gpSR_s_err = 0.00, 0.05
    # Cutoff regulator R_reg ~ Lambda_QCD^-1 (only active if R_reg > 0)
    K_Rreg_q, K_Rreg_q_err = 0.00, 0.05
    K_Rreg_s, K_Rreg_s_err = 0.00, 0.03
    # 2p-2h tensor orbital shift delta_gl_IV (active in Model II only)
    K_glIV_q, K_glIV_q_err = -0.15, 0.15
    K_glIV_s, K_glIV_s_err = 0.00, 0.05

    # Nucleon magnetic moment running derivatives (CLS 2024 EOMS O(p^3) Q2<0.7 primary)
    cls_p = nuc["CLS2024_EOMS_O_p3"]["p_Q0.7"]
    cls_n = nuc["CLS2024_EOMS_O_p3"]["n_Q0.7"]
    # Correct for CLS trajectory tr M_q = 2 m_l + m_s = const:
    #   d ln mu / d ln m_q |_{tr M} = K_q - (2 m_q / m_s) K_s, 2 m_q / m_s ~ 2/27.2 = 0.0735
    # With K_p^s ~ +0.03 +- 0.06, K_n^s ~ +0.03 +- 0.08, shift is +0.002 +- 0.006.
    traj_fac = 2.0 / 27.2
    kp_s_run, kp_s_err = 0.030, 0.060
    kn_s_run, kn_s_err = 0.030, 0.080
    kp_q_run = cls_p["K_q_run"] + traj_fac * kp_s_run  # -0.0328
    kn_q_run = cls_n["K_q_run"] + traj_fac * kn_s_run  # -0.0969
    # Uncertainties combine CLS fit error (0.015), Q2-cut (0.008/0.013), trajectory (0.005),
    # and scheme spread vs LLT1999/NLO-EOMS/NNLO-EOMS:
    kp_q_err = 0.020
    kn_q_err = 0.035

    K_q_central = {
        "g_p": kp_q_run, "g_n": kn_q_run,
        "m_pi": K_pi_q, "f_pi": K_Fpi_q, "g_A": K_gA_q,
        "m_rho": K_rho_q, "M_N": K_N_q, "M_Delta": K_Delta_q,
        "R_scale": K_R_q, "Vso_scale": K_Vso_q,
        "g_SR": K_gSR_q, "gp_SR": K_gpSR_q,
        "delta_gl_IV": K_glIV_q, "R_reg": K_Rreg_q,
    }
    K_s_central = {
        "g_p": kp_s_run, "g_n": kn_s_run,
        "m_pi": K_pi_s, "f_pi": K_Fpi_s, "g_A": K_gA_s,
        "m_rho": K_rho_s, "M_N": K_N_s, "M_Delta": K_Delta_s,
        "R_scale": K_R_s, "Vso_scale": K_Vso_s,
        "g_SR": K_gSR_s, "gp_SR": K_gpSR_s,
        "delta_gl_IV": K_glIV_s, "R_reg": K_Rreg_s,
    }

    # =========================================================================
    # 2. Euler scale-invariance check (2BC exact) & finite-diff step check
    # =========================================================================
    print("=== [1] Euler Scale-Invariance Check (exact 2BC, R_reg=1.0 fm, eps=1e-3) ===")
    eu_rb = euler_scale_check(base_cfg("87Rb", 37, 50, True, "1p3/2"), r_g, dr, w_r)
    eu_cs = euler_scale_check(base_cfg("133Cs", 55, 78, True, "0g7/2"), r_g, dr, w_r)
    print(f"  87Rb : |d mu_int|={eu_rb['mu_int_diff']:.2e}, |d mu_S|={eu_rb['mu_sachs_diff']:.2e}, |d mu_D|={eu_rb['mu_delta_diff']:.2e}")
    print(f"  133Cs: |d mu_int|={eu_cs['mu_int_diff']:.2e}, |d mu_S|={eu_cs['mu_sachs_diff']:.2e}, |d mu_D|={eu_cs['mu_delta_diff']:.2e}")

    print("\n=== [2] Finite-Difference Step Convergence (eps = 1e-4, 1e-3, 1e-2) ===")
    fd_checks = {}
    for name, Z, N, is_vp, vlab, mu_exp, _, _ in TARGETS:
        c0 = base_cfg(name, Z, N, is_vp, vlab)
        row = {}
        for eps in (1e-4, 1e-3, 1e-2):
            _, Jt, _ = compute_jacobian(c0, r_g, dr, w_r, eps=eps)
            kq, _ = combine_K(Jt, K_q_central)
            row[str(eps)] = kq
        fd_checks[name] = row
        print(f"  {name:5s}: K_q(1e-4)={row['0.0001']:+.6f}, K_q(1e-3)={row['0.001']:+.6f}, K_q(1e-2)={row['0.01']:+.6f}")

    # =========================================================================
    # 3. Model Suite & Miyagi/Experiment Comparison
    # =========================================================================
    print("\n=== [3] Model Suite (Un-tuned vs Calibrated vs Regulated vs VS-IMSRG-dressed) ===")
    ker_r0 = get_ker(r_g, w_r, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, M_N_DEFAULT, 0.0)
    ker_r1 = get_ker(r_g, w_r, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, M_N_DEFAULT, 1.0)
    ker_r08 = get_ker(r_g, w_r, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, M_N_DEFAULT, 0.8)
    ker_r12 = get_ker(r_g, w_r, M_PI_DEFAULT, F_PI_DEFAULT, G_A_DEFAULT, M_N_DEFAULT, 1.2)
    kers = {0.0: ker_r0, 0.8: ker_r08, 1.0: ker_r1, 1.2: ker_r12}

    # Define models:
    #   M0_untuned: HKW2013 g=0.19, gp=0.72, bare WS 2BC (R_reg=0), Delta-hole + Delta-2BC
    #   M1_R08 / M1_R10 / M1_R12: same with coordinate-space regulator R_reg=0.8, 1.0, 1.2 fm
    #   M1_sharp87: pair_scale=0.0 for 87Rb (sharp Z=38 subshell), 1.0 for 133Cs, R_reg=1.0
    #   M1_cal: gp_tot calibrated to match mu_exp (at R_reg=0.0; pair=0.0 for 87Rb, 1.0 for 133Cs)
    #   M2_imsrg: VS-IMSRG-calibrated (eta_S=1.58, eta_int=0.60, delta_gl_IV=-0.09, R_reg=0.0)
    #   M2_imsrg_cal: same with gp_tot calibrated to mu_exp
    #   M_no2bc: 1B-only RPA + Delta-hole (to quantify 2BC impact on K_q, K_s!)
    #   M_bcs2bc: BCS-occupied core in 2BC (vs integer subshell filling)
    #   M_dN0 / M_dN4: RPA model-space convergence check Delta_N_max = 0, 4
    model_defs = [
        ("M0_untuned_R0",    dict(R_reg=0.0, pair_rb=1.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0,  cal=False)),
        ("M1_R08",           dict(R_reg=0.8, pair_rb=1.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0,  cal=False)),
        ("M1_R10",           dict(R_reg=1.0, pair_rb=1.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0,  cal=False)),
        ("M1_R12",           dict(R_reg=1.2, pair_rb=1.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0,  cal=False)),
        ("M1_sharp87_R0",    dict(R_reg=0.0, pair_rb=0.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0,  cal=False)),
        ("M1_cal_R0",        dict(R_reg=0.0, pair_rb=0.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0,  cal=True)),
        ("M1_cal_R10",       dict(R_reg=1.0, pair_rb=0.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0,  cal=True)),
        ("M1_bcs2bc_R0",     dict(R_reg=0.0, pair_rb=1.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0,  cal=False, use_bcs_occ_2bc=True)),
        ("M2_imsrg_R0",      dict(R_reg=0.0, pair_rb=1.0, pair_cs=1.0, eta_int=0.60, eta_S=1.58, delta_gl_IV=-0.09, cal=False)),
        ("M2_imsrg_cal_R0",  dict(R_reg=0.0, pair_rb=0.0, pair_cs=1.0, eta_int=0.60, eta_S=1.58, delta_gl_IV=-0.09, cal=True)),
        ("M_no2bc_R0",       dict(R_reg=0.0, pair_rb=1.0, pair_cs=1.0, eta_int=0.0, eta_S=0.0, eta_D2b=0.0, delta_gl_IV=0.0, cal=False)),
        ("M_dN0_R0",         dict(R_reg=0.0, pair_rb=1.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0, cal=False, delta_N_max=0)),
        ("M_dN4_R0",         dict(R_reg=0.0, pair_rb=1.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0, cal=False, delta_N_max=4)),
        ("M_noDhole_R0",     dict(R_reg=0.0, pair_rb=1.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0, cal=False, include_delta_hole=False)),
        ("M_gpND035_R0",     dict(R_reg=0.0, pair_rb=0.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0, cal=True, gp_ND=0.35)),
        ("M_gpND065_R0",     dict(R_reg=0.0, pair_rb=0.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0, cal=True, gp_ND=0.65)),
        ("M_R_aws_V0fix2",   dict(R_reg=0.0, pair_rb=0.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0, cal=True, radius_mode="fixed_aws_V0fix_Vso2")),
        ("M_R_hom_Vso2",     dict(R_reg=0.0, pair_rb=0.0, pair_cs=1.0, eta_int=1.0, eta_S=1.0, delta_gl_IV=0.0, cal=True, radius_mode="homothetic_Vso2")),
    ]

    models_out = {}
    hdr = f"  {'Model':17s} | {'87Rb mu':>7s} {'gp':>4s} {'Kq':>7s} {'Ks':>7s} | {'133Cs mu':>8s} {'gp':>4s} {'Kq':>7s} {'Ks':>7s} | {'dKq':>7s}"
    print(hdr)
    for mname, opts in model_defs:
        entry = {}
        for name, Z, N, is_vp, vlab, mu_exp, _, _ in TARGETS:
            ps = opts["pair_rb"] if name == "87Rb" else opts["pair_cs"]
            c = base_cfg(
                name, Z, N, is_vp, vlab,
                R_reg=opts["R_reg"], pair_scale=ps,
                eta_int=opts["eta_int"], eta_S=opts["eta_S"],
                eta_D2b=opts.get("eta_D2b", 1.0),
                delta_gl_IV=opts["delta_gl_IV"],
                delta_N_max=opts.get("delta_N_max", 2),
                include_delta_hole=opts.get("include_delta_hole", True),
                gp_ND=opts.get("gp_ND", 0.50),
                use_bcs_occ_2bc=opts.get("use_bcs_occ_2bc", False),
            )
            cal_ok = True
            if opts["cal"]:
                gp_c, cal_ok = calibrate_gp(c, mu_exp, r_g, dr, w_r, kers[opts["R_reg"]])
                c["gp_tot"] = gp_c
            b, J, mlm = compute_jacobian(c, r_g, dr, w_r, eps=1e-3,
                                         radius_mode=opts.get("radius_mode", "homothetic_fixed_dEls"))
            kq, pq = combine_K(J, K_q_central)
            ks, ps_d = combine_K(J, K_s_central)
            entry[name] = {
                "mu_tot": b["mu_tot"], "mu_exp": mu_exp,
                "mu_1b": b["mu_1b"], "mu_2b_eff": b["mu_2b_eff"],
                "mu_int_eff": b["mu_int_eff"], "mu_S_eff": b["mu_S_eff"], "mu_D2b_eff": b["mu_D2b_eff"],
                "gp_tot": c["gp_tot"], "cal_ok": cal_ok,
                "sz_p_raw": b["r1"]["sz_p_raw"], "sz_n_raw": b["r1"]["sz_n_raw"],
                "sz_p_eff": b["r1"]["sz_p"], "sz_n_eff": b["r1"]["sz_n"],
                "lz_p": b["r1"]["lz_p"], "lz_n": b["r1"]["lz_n"],
                "q_IV_delta": b["r1"]["q_IV_delta"],
                "K_q": kq, "K_s": ks, "K_q_plus_s": kq + ks,
                "parts_q": pq, "parts_s": ps_d,
                "J": J, "meta_lm": mlm, "cfg": {k: v for k, v in c.items()},
            }
        dkq = entry["87Rb"]["K_q"] - entry["133Cs"]["K_q"]
        dkqs = entry["87Rb"]["K_q_plus_s"] - entry["133Cs"]["K_q_plus_s"]
        entry["dKq_Rb_minus_Cs"] = dkq
        entry["dKqs_Rb_minus_Cs"] = dkqs
        models_out[mname] = entry
        rb, cs = entry["87Rb"], entry["133Cs"]
        print(f"  {mname:17s} | {rb['mu_tot']:+7.3f} {rb['gp_tot']:4.2f} {rb['K_q']:+7.4f} {rb['K_s']:+7.4f} | "
              f"{cs['mu_tot']:+8.3f} {cs['gp_tot']:4.2f} {cs['K_q']:+7.4f} {cs['K_s']:+7.4f} | {dkq:+7.4f}")
        if mname in ("M1_cal_R0", "M_R_aws_V0fix2", "M_R_hom_Vso2"):
            print(f"    dln(dE_ls)/dlnR [{rb['meta_lm']['radius_mode']}]: "
                  f"Rb p={rb['meta_lm']['dln_dEls_dlnR']['p']:+.3f} n={rb['meta_lm']['dln_dEls_dlnR']['n']:+.3f}; "
                  f"Cs p={cs['meta_lm']['dln_dEls_dlnR']['p']:+.3f} n={cs['meta_lm']['dln_dEls_dlnR']['n']:+.3f}")

    # =========================================================================
    # 4. Also check Model II (eta_S=1.58, eta_int=0.60, delta_gl_IV=-0.09) on 12 Miyagi exp!
    # =========================================================================
    print("\n=== [4] Miyagi (2024) 12-Nucleus Check: Model 0 vs Model II (with Delta-hole) ===")
    e0, e2 = [], []
    for name, Z, N, is_vp, vlab, mu1bm, mu2bm, mutotm, muexp in MIYAGI_2024_BENCH:
        c0 = base_cfg(name, Z, N, is_vp, vlab, delta_gl_IV=0.0, eta_int=1.0, eta_S=1.0)
        c2 = base_cfg(name, Z, N, is_vp, vlab, delta_gl_IV=-0.09, eta_int=0.60, eta_S=1.58)
        b0 = eval_full_nucleus(c0, r_g, dr, w_r, ker=ker_r0)
        b2 = eval_full_nucleus(c2, r_g, dr, w_r, ker=ker_r0)
        e0.append(b0["mu_tot"] - muexp)
        e2.append(b2["mu_tot"] - muexp)
        print(f"  {name:6s} {vlab:6s} | M0={b0['mu_tot']:+6.3f} ({b0['mu_tot']-muexp:+6.3f}) | M2={b2['mu_tot']:+6.3f} ({b2['mu_tot']-muexp:+6.3f}) | Exp={muexp:+6.3f}")
    rms_m0 = float(np.sqrt(np.mean(np.square(e0))))
    rms_m2 = float(np.sqrt(np.mean(np.square(e2))))
    print(f"  RMS vs Exp: M0={rms_m0:.3f} mu_N, M2={rms_m2:.3f} mu_N")

    # =========================================================================
    # 5. Detailed Term-by-Term Decomposition of Primary Model (M1_cal_R0 + M0_untuned_R0)
    # =========================================================================
    # Choose primary central model = M0_untuned_R0? Wait: M1_cal_R0 reproduces mu_exp exactly
    # (just like FT2006) AND uses sharp Z=38 subshell for 87Rb (gp=0.84 vs 0.72), while
    # M0_untuned_R0 (un-tuned g=0.19, gp=0.72) and M2_imsrg_cal_R0 (VS-IMSRG dressed)
    # quantify the full nuclear-structure systematic! Let's print full breakdown for M0 & M1_cal & M2_cal.
    primary_key = "M1_cal_R0"
    print(f"\n=== [5] Term-by-Term Decomposition (Primary: {primary_key}, Running mu_N) ===")
    for name in ("87Rb", "133Cs"):
        e = models_out[primary_key][name]
        print(f"\n  --- {name} (mu_tot={e['mu_tot']:+.4f}, exp={e['mu_exp']:+.4f}, gp_tot={e['gp_tot']:.3f}) ---")
        print(f"    1B={e['mu_1b']:+.4f} (szp_raw={e['sz_p_raw']:+.4f}, szn_raw={e['sz_n_raw']:+.4f}, lzp={e['lz_p']:+.4f}, qD={e['q_IV_delta']:.4f})")
        print(f"    2B={e['mu_2b_eff']:+.4f} (int={e['mu_int_eff']:+.4f}, Sachs={e['mu_S_eff']:+.4f}, Delta_est={e['mu_D2b_eff']:+.4f})")
        print(f"    {'param':12s} | {'J_tot':>8s} {'J_1B':>8s} {'J_int':>8s} {'J_S':>8s} {'J_D2':>8s} | {'dKq':>8s} {'dKs':>8s}")
        for pk in K_q_central:
            j = e["J"][pk]
            print(f"    {pk:12s} | {j['tot']:+8.4f} {j['1b']:+8.4f} {j['2b_int']:+8.4f} {j['2b_S']:+8.4f} {j['2b_D']:+8.4f} | "
                  f"{e['parts_q'][pk]:+8.4f} {e['parts_s'][pk]:+8.4f}")
        print(f"    TOTAL: K_q(run)={e['K_q']:+.4f}, K_s(run)={e['K_s']:+.4f}, K_q+K_s(run)={e['K_q_plus_s']:+.4f}")
        print(f"    FIXED mu_N: K_q(fix)={e['K_q']-K_N_q:+.4f}, K_s(fix)={e['K_s']-K_N_s:+.4f}, K_q+K_s(fix)={e['K_q_plus_s']-K_N_q-K_N_s:+.4f}")

    # =========================================================================
    # 6. Nucleon-Input Scheme Comparison (using Primary nuclear Jacobian!)
    # =========================================================================
    print(f"\n=== [6] Nucleon-Input Scheme Sensitivity (Primary nuclear model: {primary_key}, Running mu_N) ===")
    schemes = [
        ("CLS2024_EOMS_Q0.7_corr", kp_q_run, kn_q_run, kp_s_run, kn_s_run),
        ("CLS2024_EOMS_Q0.6_corr", nuc["CLS2024_EOMS_O_p3"]["p_Q0.6"]["K_q_run"] + traj_fac*kp_s_run,
                                   nuc["CLS2024_EOMS_O_p3"]["n_Q0.6"]["K_q_run"] + traj_fac*kn_s_run, kp_s_run, kn_s_run),
        ("LLT1999_Pade+KN",        nuc["LLT1999_fixed"]["kp_q_run"], nuc["LLT1999_fixed"]["kn_q_run"],
                                   -0.013 + K_N_s, 0.0013 + K_N_s),
        ("EOMS_NLO_SU3+KN",        nuc["EOMS_SU3_SU2"]["EOMS_NLO_SU3_exact_pn"]["kp_q_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NLO_SU3_exact_pn"]["kn_q_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NLO_SU3_exact_pn"]["kp_s_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NLO_SU3_exact_pn"]["kn_s_run"]),
        ("EOMS_NLO_SU2+KN",        nuc["EOMS_SU3_SU2"]["EOMS_NLO_SU2_exact_pn"]["kp_q_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NLO_SU2_exact_pn"]["kn_q_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NLO_SU2_exact_pn"]["kp_s_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NLO_SU2_exact_pn"]["kn_s_run"]),
        ("Xiao2018_NNLO_expI+KN",  nuc["EOMS_SU3_SU2"]["EOMS_NNLO_exp_SetI"]["kp_q_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NNLO_exp_SetI"]["kn_q_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NNLO_exp_SetI"]["kp_s_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NNLO_exp_SetI"]["kn_s_run"]),
        ("Xiao2018_NNLO_latI+KN",  nuc["EOMS_SU3_SU2"]["EOMS_NNLO_lat_SetI"]["kp_q_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NNLO_lat_SetI"]["kn_q_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NNLO_lat_SetI"]["kp_s_run"],
                                   nuc["EOMS_SU3_SU2"]["EOMS_NNLO_lat_SetI"]["kn_s_run"]),
    ]
    scheme_out = {}
    for sname, kpq, knq, kps, kns in schemes:
        kq_in = dict(K_q_central, g_p=kpq, g_n=knq)
        ks_in = dict(K_s_central, g_p=kps, g_n=kns)
        kq_rb, _ = combine_K(models_out[primary_key]["87Rb"]["J"], kq_in)
        ks_rb, _ = combine_K(models_out[primary_key]["87Rb"]["J"], ks_in)
        kq_cs, _ = combine_K(models_out[primary_key]["133Cs"]["J"], kq_in)
        ks_cs, _ = combine_K(models_out[primary_key]["133Cs"]["J"], ks_in)
        scheme_out[sname] = {
            "87Rb":  {"K_q": kq_rb, "K_s": ks_rb, "K_q_plus_s": kq_rb + ks_rb},
            "133Cs": {"K_q": kq_cs, "K_s": ks_cs, "K_q_plus_s": kq_cs + ks_cs},
            "dKq": kq_rb - kq_cs,
        }
        print(f"  {sname:23s} | Rb: Kq={kq_rb:+.4f}, Ks={ks_rb:+.4f} | Cs: Kq={kq_cs:+.4f}, Ks={ks_cs:+.4f} | dKq={kq_rb-kq_cs:+.4f}")

    # =========================================================================
    # 7. Decoupled Free-v2 BCS Occupation-Rearrangement Diagnostic
    #    Keeps the full radius_mode scaling (a_ws, V0, Vso, C0, rho0) and frees
    #    ONLY the BCS occupations v_k^2 (fix_v2=False). Computed for the primary
    #    calibrated model M1_cal_R0 (plus gap scan at 0.3*Delta_emp with and
    #    without g' retuning), the alternative radius prescriptions, and M0.
    # =========================================================================
    print("\n=== [7] Decoupled Free-v2 BCS Rearrangement Diagnostic (retaining radius_mode scaling) ===")
    bcs_diag = {"primary_M1_cal_R0": {}, "M0_untuned_R0": {}, "133Cs_gap_and_radius_scan": {}}
    for name in ("87Rb", "133Cs"):
        c_prim = dict(models_out[primary_key][name]["cfg"])
        _, J_free, _ = compute_jacobian(c_prim, r_g, dr, w_r, eps=1e-3, fix_v2=False,
                                        radius_mode="homothetic_fixed_dEls")
        kq_free, _ = combine_K(J_free, K_q_central)
        ks_free, _ = combine_K(J_free, K_s_central)
        kq_fix = models_out[primary_key][name]["K_q"]
        ks_fix = models_out[primary_key][name]["K_s"]
        bcs_diag["primary_M1_cal_R0"][name] = {
            "pair_scale": c_prim["pair_scale"],
            "gp_tot": c_prim["gp_tot"],
            "J_R_fix": models_out[primary_key][name]["J"]["R_scale"]["tot"],
            "J_R_free": J_free["R_scale"]["tot"],
            "J_Vso_fix": models_out[primary_key][name]["J"]["Vso_scale"]["tot"],
            "J_Vso_free": J_free["Vso_scale"]["tot"],
            "J_MN_fix": models_out[primary_key][name]["J"]["M_N"]["tot"],
            "J_MN_free": J_free["M_N"]["tot"],
            "K_q_fix_v2": kq_fix,
            "K_q_free_v2": kq_free,
            "delta_K_q": kq_free - kq_fix,
            "K_s_fix_v2": ks_fix,
            "K_s_free_v2": ks_free,
            "delta_K_s": ks_free - ks_fix,
        }
        print(f"  M1_cal_R0 {name:5s} (ps={c_prim['pair_scale']:.1f}, gp={c_prim['gp_tot']:.3f}): "
              f"K_q {kq_fix:+.4f} -> {kq_free:+.4f} [diff={kq_free-kq_fix:+.4f}, dKs={ks_free-ks_fix:+.4f}; "
              f"J_R={J_free['R_scale']['tot']:+.3f}, J_Vso={J_free['Vso_scale']['tot']:+.3f}]")

        c_m0 = dict(models_out["M0_untuned_R0"][name]["cfg"])
        _, J_free_m0, _ = compute_jacobian(c_m0, r_g, dr, w_r, eps=1e-3, fix_v2=False,
                                           radius_mode="homothetic_fixed_dEls")
        kq_fm0, _ = combine_K(J_free_m0, K_q_central)
        ks_fm0, _ = combine_K(J_free_m0, K_s_central)
        kq_m0 = models_out["M0_untuned_R0"][name]["K_q"]
        ks_m0 = models_out["M0_untuned_R0"][name]["K_s"]
        bcs_diag["M0_untuned_R0"][name] = {
            "pair_scale": c_m0["pair_scale"],
            "gp_tot": c_m0["gp_tot"],
            "J_R_free": J_free_m0["R_scale"]["tot"],
            "J_Vso_free": J_free_m0["Vso_scale"]["tot"],
            "K_q_fix_v2": kq_m0,
            "K_q_free_v2": kq_fm0,
            "delta_K_q": kq_fm0 - kq_m0,
            "K_s_fix_v2": ks_m0,
            "K_s_free_v2": ks_fm0,
            "delta_K_s": ks_fm0 - ks_m0,
        }
        print(f"  M0_untuned {name:5s} (ps={c_m0['pair_scale']:.1f}, gp={c_m0['gp_tot']:.3f}): "
              f"K_q {kq_m0:+.4f} -> {kq_fm0:+.4f} [diff={kq_fm0-kq_m0:+.4f}, dKs={ks_fm0-ks_m0:+.4f}]")

    # Detailed 133Cs scan: radius_mode x (pair_scale=1.0, 0.3 without retuning, 0.3 with retuning)
    c_cs_cal = dict(models_out[primary_key]["133Cs"]["cfg"])
    c_cs_p03_nr = dict(c_cs_cal, pair_scale=0.3)
    gp_cs_p03_rt, _ = calibrate_gp(c_cs_p03_nr, 2.582025, r_g, dr, w_r, ker_r0)
    c_cs_p03_rt = dict(c_cs_p03_nr, gp_tot=gp_cs_p03_rt)
    scan_cases = [
        ("homothetic_fixed_dEls_ps1.0",  c_cs_cal,    "homothetic_fixed_dEls"),
        ("homothetic_fixed_dEls_ps0.3_noretune", c_cs_p03_nr, "homothetic_fixed_dEls"),
        ("homothetic_fixed_dEls_ps0.3_retuned",  c_cs_p03_rt, "homothetic_fixed_dEls"),
        ("fixed_aws_V0fix_Vso2_ps1.0",   c_cs_cal,    "fixed_aws_V0fix_Vso2"),
        ("fixed_aws_V0fix_Vso2_ps0.3_noretune",  c_cs_p03_nr, "fixed_aws_V0fix_Vso2"),
        ("homothetic_Vso2_ps1.0",        c_cs_cal,    "homothetic_Vso2"),
        ("homothetic_Vso2_ps0.3_noretune",       c_cs_p03_nr, "homothetic_Vso2"),
    ]
    J_cs_free_ps1 = {}
    for tag, cfg_s, rmode in scan_cases:
        _, Jf_s, _ = compute_jacobian(cfg_s, r_g, dr, w_r, eps=1e-3, fix_v2=True, radius_mode=rmode)
        _, Ju_s, _ = compute_jacobian(cfg_s, r_g, dr, w_r, eps=1e-3, fix_v2=False, radius_mode=rmode)
        if tag.endswith("_ps1.0"):
            J_cs_free_ps1[rmode] = Ju_s
        kqf_s, _ = combine_K(Jf_s, K_q_central)
        kqu_s, _ = combine_K(Ju_s, K_q_central)
        ksf_s, _ = combine_K(Jf_s, K_s_central)
        ksu_s, _ = combine_K(Ju_s, K_s_central)
        # Measure d(e(1d5/2) - e(0g7/2)) / d ln R for this radius_mode
        eps_g = 1e-3
        lam_p, lam_m = math.exp(eps_g), math.exp(-eps_g)
        def _sp_gap(lam):
            if rmode == "homothetic_fixed_dEls":
                kw = dict(R_scale=lam, a_diff=cfg_s["a_ws"]*lam, V0_scale=lam**(-2), Vso_scale=lam**4)
            elif rmode == "fixed_aws_V0fix_Vso2":
                kw = dict(R_scale=lam, a_diff=cfg_s["a_ws"], V0_scale=1.0, Vso_scale=lam**2)
            else:
                kw = dict(R_scale=lam, a_diff=cfg_s["a_ws"]*lam, V0_scale=lam**(-2), Vso_scale=lam**2)
            sp = build_ws_spectrum(55, 78, True, r_g, dr, l_max=6, n_per_ch=5,
                                   r0_so=1.27, m_N=cfg_s["M_N"], r0=cfg_s["r0_ws"], **kw)
            return next(s["e"] for s in sp if s["label"] == "1d5/2") - next(s["e"] for s in sp if s["label"] == "0g7/2")
        dgap_dlnR = (_sp_gap(lam_p) - _sp_gap(lam_m)) / (2.0 * eps_g)
        bcs_diag["133Cs_gap_and_radius_scan"][tag] = {
            "radius_mode": rmode, "pair_scale": cfg_s["pair_scale"], "gp_tot": cfg_s["gp_tot"],
            "d_gap_1d5_0g7_dlnR_MeV": dgap_dlnR,
            "K_q_fix_v2": kqf_s, "K_q_free_v2": kqu_s, "delta_K_q": kqu_s - kqf_s,
            "K_s_fix_v2": ksf_s, "K_s_free_v2": ksu_s, "delta_K_s": ksu_s - ksf_s,
            "J_R_fix": Jf_s["R_scale"]["tot"], "J_R_free": Ju_s["R_scale"]["tot"],
            "J_Vso_fix": Jf_s["Vso_scale"]["tot"], "J_Vso_free": Ju_s["Vso_scale"]["tot"],
        }
        print(f"  133Cs {tag:38s}: K_q {kqf_s:+.4f} -> {kqu_s:+.4f} [diff={kqu_s-kqf_s:+.4f}, dgap/dlnR={dgap_dlnR:+.2f} MeV]")

    # Robustness checks on 133Cs BCS rearrangement:
    # (a) Vary Vso_scale (0.90, 1.00, 1.05) -> doublet splitting +469 keV to -105 keV
    # (b) Check regulated (M1_cal_R10) and VS-IMSRG-dressed (M2_imsrg_cal_R0) models
    # (c) Direct pairing-gap derivative d ln mu / d ln Delta_pair
    bcs_diag["133Cs_doublet_splitting_robustness"] = {}
    for vs in (0.90, 1.00, 1.05):
        sp_v = build_ws_spectrum(55, 78, True, r_g, dr, l_max=6, n_per_ch=5, Vso_scale=vs)
        gap_keV = (next(s["e"] for s in sp_v if s["label"] == "1d5/2")
                   - next(s["e"] for s in sp_v if s["label"] == "0g7/2")) * 1000.0
        if vs == 1.00:
            kqf_v = bcs_diag["primary_M1_cal_R0"]["133Cs"]["K_q_fix_v2"]
            kqu_v = bcs_diag["primary_M1_cal_R0"]["133Cs"]["K_q_free_v2"]
        else:
            c_v = dict(c_cs_cal, Vso_scale=vs)
            _, Jf_v, _ = compute_jacobian(c_v, r_g, dr, w_r, eps=1e-3, fix_v2=True, radius_mode="homothetic_fixed_dEls")
            _, Ju_v, _ = compute_jacobian(c_v, r_g, dr, w_r, eps=1e-3, fix_v2=False, radius_mode="homothetic_fixed_dEls")
            kqf_v, _ = combine_K(Jf_v, K_q_central)
            kqu_v, _ = combine_K(Ju_v, K_q_central)
        bcs_diag["133Cs_doublet_splitting_robustness"][f"Vso_{vs:.2f}"] = {
            "gap_1d5_minus_0g7_keV": gap_keV,
            "K_q_fix_v2": kqf_v, "K_q_free_v2": kqu_v, "delta_K_q": kqu_v - kqf_v,
        }
        print(f"  133Cs doublet check Vso={vs:.2f} (gap={gap_keV:+6.1f} keV): K_q {kqf_v:+.4f} -> {kqu_v:+.4f} [diff={kqu_v-kqf_v:+.4f}]")

    bcs_diag["133Cs_model_robustness"] = {}
    for m_chk in ("M1_cal_R10", "M2_imsrg_cal_R0"):
        c_chk = dict(models_out[m_chk]["133Cs"]["cfg"])
        _, Ju_chk, _ = compute_jacobian(c_chk, r_g, dr, w_r, eps=1e-3, fix_v2=False, radius_mode="homothetic_fixed_dEls")
        kqf_chk = models_out[m_chk]["133Cs"]["K_q"]
        kqu_chk, _ = combine_K(Ju_chk, K_q_central)
        bcs_diag["133Cs_model_robustness"][m_chk] = {
            "K_q_fix_v2": kqf_chk, "K_q_free_v2": kqu_chk, "delta_K_q": kqu_chk - kqf_chk,
        }
        print(f"  133Cs model check {m_chk:16s}: K_q {kqf_chk:+.4f} -> {kqu_chk:+.4f} [diff={kqu_chk-kqf_chk:+.4f}]")

    eps_d = 1e-3
    mu_dp_0 = models_out[primary_key]["133Cs"]["mu_tot"]
    mu_dp_p = eval_full_nucleus(dict(c_cs_cal, pair_scale=math.exp(eps_d)), r_g, dr, w_r, ker=ker_r0)["mu_tot"]
    mu_dp_m = eval_full_nucleus(dict(c_cs_cal, pair_scale=math.exp(-eps_d)), r_g, dr, w_r, ker=ker_r0)["mu_tot"]
    J_Delta_pair_cs = (mu_dp_p - mu_dp_m) / (2.0 * eps_d * mu_dp_0)
    bcs_diag["133Cs_dlnmu_dlnDelta_pair"] = J_Delta_pair_cs
    print(f"  133Cs direct pairing-gap sensitivity d ln mu / d ln Delta_pair = {J_Delta_pair_cs:+.5f}")

    # Self-consistent constant-G BCS check for 133Cs (e < 5.0 MeV active window matching solve_bcs):
    # Quantifies additional gap-evolution shift on top of fixed-Delta free-v2 under G ~ R^0, R^-2, R^-3.
    from scipy.optimize import brentq as _brentq
    _orig_solve_bcs = mr.solve_bcs
    def _eval_cs_scaled_D(p_fac, n_fac):
        def _patched_bcs(spec, N_target, delta_target, block_label=None):
            return _orig_solve_bcs(spec, N_target, delta_target * (p_fac if N_target == 55 else n_fac), block_label=block_label)
        mr.solve_bcs = _patched_bcs
        try:
            return eval_full_nucleus(c_cs_cal, r_g, dr, w_r, ker=ker_r0)["mu_tot"]
        finally:
            mr.solve_bcs = _orig_solve_bcs
    J_Dp_cs = (_eval_cs_scaled_D(math.exp(eps_d), 1.0) - _eval_cs_scaled_D(math.exp(-eps_d), 1.0)) / (2.0 * eps_d * mu_dp_0)
    J_Dn_cs = (_eval_cs_scaled_D(1.0, math.exp(eps_d)) - _eval_cs_scaled_D(1.0, math.exp(-eps_d))) / (2.0 * eps_d * mu_dp_0)

    def _cal_constG(spec, N_t, D0, blk_lbl):
        _, _, lam0, blk = mr.solve_bcs(spec, N_t, D0, block_label=blk_lbl)
        act_lbls = {st["label"] for st in spec if st["e"] < 5.0}
        inv_G = 0.0
        for i, st in enumerate(spec):
            if st["label"] not in act_lbls:
                continue
            edeg = max(0.0, float(st["deg"]) - 2.0) if (blk is not None and i == blk) else float(st["deg"])
            inv_G += (edeg / 4.0) / math.sqrt((st["e"] - lam0)**2 + D0**2)
        return 1.0 / inv_G, act_lbls

    def _solve_constG(spec, N_t, Gv, blk_lbl, act_lbls):
        act = [i for i, st in enumerate(spec) if st["label"] in act_lbls]
        blk = next((i for i, st in enumerate(spec) if st["label"] == blk_lbl), None) if blk_lbl else None
        edegs = [max(0.0, float(spec[i]["deg"]) - 2.0) if (blk is not None and i == blk) else float(spec[i]["deg"]) for i in act]
        n_pair = N_t - (1 if blk is not None else 0)
        emin = min(spec[i]["e"] for i in act) - 10.0
        emax = max(spec[i]["e"] for i in act) + 10.0
        def _gap_res(D):
            lam = _brentq(lambda l: sum(ed * 0.5 * (1.0 - (spec[i]["e"] - l) / math.sqrt((spec[i]["e"] - l)**2 + D**2))
                                        for i, ed in zip(act, edegs) if ed > 0) - n_pair, emin, emax)
            return sum((ed / 4.0) / math.sqrt((spec[i]["e"] - lam)**2 + D**2) for i, ed in zip(act, edegs) if ed > 0) - 1.0 / Gv
        return 0.0 if _gap_res(1e-4) <= 0 else float(_brentq(_gap_res, 1e-4, 15.0))

    D_emp_cs = 12.0 / math.sqrt(133.0)
    sp_p0_cs = build_ws_spectrum(55, 78, True, r_g, dr, l_max=6, n_per_ch=5)
    sp_n0_cs = build_ws_spectrum(55, 78, False, r_g, dr, l_max=6, n_per_ch=5)
    Gp_cs, act_p_cs = _cal_constG(sp_p0_cs, 55, D_emp_cs, "0g7/2")
    Gn_cs, act_n_cs = _cal_constG(sp_n0_cs, 78, D_emp_cs, None)
    lam_p_d, lam_m_d = math.exp(eps_d), math.exp(-eps_d)
    spp_Rp = build_ws_spectrum(55, 78, True, r_g, dr, l_max=6, n_per_ch=5, R_scale=lam_p_d, a_diff=0.67*lam_p_d, V0_scale=lam_p_d**(-2), Vso_scale=lam_p_d**4)
    spp_Rm = build_ws_spectrum(55, 78, True, r_g, dr, l_max=6, n_per_ch=5, R_scale=lam_m_d, a_diff=0.67*lam_m_d, V0_scale=lam_m_d**(-2), Vso_scale=lam_m_d**4)
    spn_Rp = build_ws_spectrum(55, 78, False, r_g, dr, l_max=6, n_per_ch=5, R_scale=lam_p_d, a_diff=0.67*lam_p_d, V0_scale=lam_p_d**(-2), Vso_scale=lam_p_d**4)
    spn_Rm = build_ws_spectrum(55, 78, False, r_g, dr, l_max=6, n_per_ch=5, R_scale=lam_m_d, a_diff=0.67*lam_m_d, V0_scale=lam_m_d**(-2), Vso_scale=lam_m_d**4)
    spp_Vp = build_ws_spectrum(55, 78, True, r_g, dr, l_max=6, n_per_ch=5, Vso_scale=lam_p_d)
    spp_Vm = build_ws_spectrum(55, 78, True, r_g, dr, l_max=6, n_per_ch=5, Vso_scale=lam_m_d)
    spn_Vp = build_ws_spectrum(55, 78, False, r_g, dr, l_max=6, n_per_ch=5, Vso_scale=lam_p_d)
    spn_Vm = build_ws_spectrum(55, 78, False, r_g, dr, l_max=6, n_per_ch=5, Vso_scale=lam_m_d)
    spp_Mp = build_ws_spectrum(55, 78, True, r_g, dr, l_max=6, n_per_ch=5, m_N=M_N_DEFAULT*lam_p_d)
    spp_Mm = build_ws_spectrum(55, 78, True, r_g, dr, l_max=6, n_per_ch=5, m_N=M_N_DEFAULT*lam_m_d)
    spn_Mp = build_ws_spectrum(55, 78, False, r_g, dr, l_max=6, n_per_ch=5, m_N=M_N_DEFAULT*lam_p_d)
    spn_Mm = build_ws_spectrum(55, 78, False, r_g, dr, l_max=6, n_per_ch=5, m_N=M_N_DEFAULT*lam_m_d)
    dlnDp_V = (math.log(_solve_constG(spp_Vp, 55, Gp_cs, "0g7/2", act_p_cs)) - math.log(_solve_constG(spp_Vm, 55, Gp_cs, "0g7/2", act_p_cs))) / (2.0 * eps_d)
    dlnDn_V = (math.log(_solve_constG(spn_Vp, 78, Gn_cs, None, act_n_cs)) - math.log(_solve_constG(spn_Vm, 78, Gn_cs, None, act_n_cs))) / (2.0 * eps_d)
    dlnDp_M = (math.log(_solve_constG(spp_Mp, 55, Gp_cs, "0g7/2", act_p_cs)) - math.log(_solve_constG(spp_Mm, 55, Gp_cs, "0g7/2", act_p_cs))) / (2.0 * eps_d)
    dlnDn_M = (math.log(_solve_constG(spn_Mp, 78, Gn_cs, None, act_n_cs)) - math.log(_solve_constG(spn_Mm, 78, Gn_cs, None, act_n_cs))) / (2.0 * eps_d)
    constG_out = {"Gp_A_MeV": Gp_cs * 133.0, "Gn_A_MeV": Gn_cs * 133.0,
                  "J_Delta_p": J_Dp_cs, "J_Delta_n": J_Dn_cs,
                  "dlnDp_dlnVso": dlnDp_V, "dlnDn_dlnVso": dlnDn_V,
                  "dlnDp_dlnMN": dlnDp_M, "dlnDn_dlnMN": dlnDn_M, "scalings": {}}
    kq_cs_free_base = bcs_diag["primary_M1_cal_R0"]["133Cs"]["K_q_free_v2"]
    for g_exp in (0, -2, -3):
        dlnDp_R = (math.log(_solve_constG(spp_Rp, 55, Gp_cs * (lam_p_d**g_exp), "0g7/2", act_p_cs))
                   - math.log(_solve_constG(spp_Rm, 55, Gp_cs * (lam_m_d**g_exp), "0g7/2", act_p_cs))) / (2.0 * eps_d)
        dlnDn_R = (math.log(_solve_constG(spn_Rp, 78, Gn_cs * (lam_p_d**g_exp), None, act_n_cs))
                   - math.log(_solve_constG(spn_Rm, 78, Gn_cs * (lam_m_d**g_exp), None, act_n_cs))) / (2.0 * eps_d)
        extra_kq = ((J_Dp_cs * dlnDp_R + J_Dn_cs * dlnDn_R) * K_R_q
                    + (J_Dp_cs * dlnDp_V + J_Dn_cs * dlnDn_V) * K_Vso_q
                    + (J_Dp_cs * dlnDp_M + J_Dn_cs * dlnDn_M) * K_N_q)
        constG_out["scalings"][f"G_R{g_exp:+d}"] = {
            "dlnDp_dlnR": dlnDp_R, "dlnDn_dlnR": dlnDn_R,
            "extra_delta_K_q_on_free_v2": extra_kq,
            "K_q_constG_total": kq_cs_free_base + extra_kq,
        }
    bcs_diag["133Cs_self_consistent_constG_bcs"] = constG_out
    print(f"  133Cs const-G BCS (Gp*A={Gp_cs*133:.2f}, Gn*A={Gn_cs*133:.2f} MeV; J_Dp={J_Dp_cs:+.5f}, J_Dn={J_Dn_cs:+.5f}): "
          + ", ".join(f"{k}: dKq={v['extra_delta_K_q_on_free_v2']:+.4f} (tot={v['K_q_constG_total']:+.4f})"
                      for k, v in constG_out["scalings"].items()))

    # =========================================================================
    # 7b. Physical Radius-Scaling Diagnostics (Matter RMS Radius, Binding-Energy
    #     Response K_B^q, and Dimensionful-vs-Dimensionless Residual Interaction)
    # =========================================================================
    print("\n=== [7b] Radius-Scaling Physics Diagnostics (dln R_mat / dln R, K_B^q, C0~1 check) ===")
    radius_phys_diag = {}
    for name, Z, N, is_vp, vlab, mu_exp, _, _ in TARGETS:
        c_p = dict(models_out[primary_key][name]["cfg"])
        b_p = eval_full_nucleus(c_p, r_g, dr, w_r, ker=ker_r0, return_decomp=True)
        v2p_f, v2n_f = b_p["r1"]["v2_p"], b_p["r1"]["v2_n"]
        mu0_p = b_p["mu_tot"]
        KQ0_p = models_out[primary_key][name]["K_q"]
        JR0_p = models_out[primary_key][name]["J"]["R_scale"]["tot"]
        magic = {2, 8, 20, 28, 50, 82, 126}
        has_pair_p = (Z not in magic) and (c_p["pair_scale"] > 1e-6)

        def _rmat_and_eval(rmode, lam):
            if rmode == "homothetic_fixed_dEls":
                kw = dict(R_scale=lam, a_diff=c_p["a_ws"]*lam, V0_scale=lam**(-2), Vso_scale=lam**4)
            elif rmode == "fixed_aws_V0fix_Vso2":
                kw = dict(R_scale=lam, a_diff=c_p["a_ws"], V0_scale=1.0, Vso_scale=lam**2)
            else:
                kw = dict(R_scale=lam, a_diff=c_p["a_ws"]*lam, V0_scale=lam**(-2), Vso_scale=lam**2)
            spp = build_ws_spectrum(Z, N, True, r_g, dr, l_max=6, n_per_ch=5, r0_so=1.27, m_N=c_p["M_N"], r0=c_p["r0_ws"], **kw)
            spn = build_ws_spectrum(Z, N, False, r_g, dr, l_max=6, n_per_ch=5, r0_so=1.27, m_N=c_p["M_N"], r0=c_p["r0_ws"], **kw)
            def _rms(sp, vd, is_p_sp):
                r2s, ns = 0.0, 0.0
                for s in sp:
                    v = vd[s["label"]]
                    occ = (1.0 + max(0.0, s["deg"] - 2.0) * v) if (is_p_sp and s["label"] == vlab and has_pair_p) else s["deg"] * v
                    r2s += occ * float(np.sum(s["u"]**2 * r_g**2) * dr)
                    ns += occ
                return math.sqrt(r2s / ns), ns
            Rp, Np = _rms(spp, v2p_f, True)
            Rn, Nn = _rms(spn, v2n_f, False)
            Rmat = math.sqrt((Np * Rp**2 + Nn * Rn**2) / (Np + Nn))
            vs = next(s for s in spp if s["label"] == vlab)
            rval = math.sqrt(float(np.sum(vs["u"]**2 * r_g**2) * dr))
            return Rp, Rmat, vs["e"], rval

        entry_rp = {}
        for mkey, rmode in [("M1_cal_R0", "homothetic_fixed_dEls"),
                            ("M_R_aws_V0fix2", "fixed_aws_V0fix_Vso2"),
                            ("M_R_hom_Vso2", "homothetic_Vso2")]:
            Rp_p, Rm_p, ev_p, rv_p = _rmat_and_eval(rmode, lam_p_d)
            Rp_m, Rm_m, ev_m, rv_m = _rmat_and_eval(rmode, lam_m_d)
            dlnRp = (math.log(Rp_p) - math.log(Rp_m)) / (2.0 * eps_d)
            dlnRm = (math.log(Rm_p) - math.log(Rm_m)) / (2.0 * eps_d)
            dlnrv = (math.log(rv_p) - math.log(rv_m)) / (2.0 * eps_d)
            deval = (ev_p - ev_m) / (2.0 * eps_d)
            ev0 = 0.5 * (ev_p + ev_m)
            KB_q = -(deval / abs(ev0)) * K_R_q
            JR_m = models_out[mkey][name]["J"]["R_scale"]["tot"]
            Kq_m = models_out[mkey][name]["K_q"]
            Kq_norm = Kq_m + JR_m * (1.0 / dlnRm - 1.0) * K_R_q
            entry_rp[mkey] = {
                "radius_mode": rmode,
                "dlnR_p_dlnR": dlnRp, "dlnR_mat_dlnR": dlnRm, "dlnr_val_dlnR": dlnrv,
                "de_val_dlnR_MeV": deval, "K_B_val_q": KB_q,
                "K_q": Kq_m, "K_q_norm_Rmat": Kq_norm,
            }
            print(f"  {name:5s} {mkey:15s}: dlnRmat/dlnR={dlnRm:+.3f}, K_B^q={KB_q:+.2f}, K_q={Kq_m:+.4f}, K_q(norm Rmat)={Kq_norm:+.4f}")

        # Fixed dimensionful residual interaction (C0~1, rho~R^-3) under homothetic_fixed_dEls & homothetic_Vso2
        for tag_c0, vso_e in [("fixed_dimful_V_fixed_dEls", 4), ("fixed_dimful_V_Vso2", 2)]:
            cp_c = dict(c_p, R_scale=lam_p_d, a_ws=c_p["a_ws"]*lam_p_d, V0_scale=lam_p_d**(-2),
                        Vso_scale=c_p["Vso_scale"]*(lam_p_d**vso_e), c0_scale=1.0, rho0_scale=lam_p_d**(-3))
            cm_c = dict(c_p, R_scale=lam_m_d, a_ws=c_p["a_ws"]*lam_m_d, V0_scale=lam_m_d**(-2),
                        Vso_scale=c_p["Vso_scale"]*(lam_m_d**vso_e), c0_scale=1.0, rho0_scale=lam_m_d**(-3))
            jr_c = (eval_full_nucleus(cp_c, r_g, dr, w_r, ker=ker_r0, fixed_v2_p=v2p_f, fixed_v2_n=v2n_f)["mu_tot"]
                    - eval_full_nucleus(cm_c, r_g, dr, w_r, ker=ker_r0, fixed_v2_p=v2p_f, fixed_v2_n=v2n_f)["mu_tot"]) / (2.0 * eps_d * mu0_p)
            kq_c = KQ0_p + (jr_c - JR0_p) * K_R_q
            entry_rp[tag_c0] = {"J_R": jr_c, "K_q": kq_c}
            print(f"  {name:5s} {tag_c0:26s}: J_R={jr_c:+.4f}, K_q={kq_c:+.4f}")
        radius_phys_diag[name] = entry_rp

    # =========================================================================
    # 8. Correlated Monte Carlo Uncertainty Budget (N_MC = 50000)
    #    Propagates ALL hadronic + nucleon + nuclear-medium + 2BC/many-body
    #    model uncertainties, including:
    #      - Full-envelope radius-prescription systematic sys_R_prescr
    #        (maximum full distance from primary M1_cal_R0 across alternative
    #        prescriptions M_R_aws_V0fix2 and M_R_hom_Vso2, since M1_cal_R0 sits
    #        at one end of the prescription family)
    #      - BCS occupation-rearrangement systematic sys_bcs_rearr from the
    #        decoupled primary diagnostic (0.0000 for 87Rb at ps=0, +0.0420 for
    #        133Cs at ps=1.0).
    # =========================================================================
    rng = np.random.default_rng(20261225)
    N_MC = 50000
    N_HALF = N_MC // 2

    def _anti_std(n_half=N_HALF):
        z = rng.normal(0.0, 1.0, size=n_half)
        return np.concatenate([z, -z])

    J_rb = models_out[primary_key]["87Rb"]["J"]
    J_cs = models_out[primary_key]["133Cs"]["J"]

    # Direct nuclear-model shift vectors from our computed model table:
    def model_diff(m_a, m_b, obs):
        if obs == "dKq":
            return models_out[m_a]["dKq_Rb_minus_Cs"] - models_out[m_b]["dKq_Rb_minus_Cs"]
        nuc_n, field = obs
        return models_out[m_a][nuc_n][field] - models_out[m_b][nuc_n][field]

    # One-sided model systematics use 1.0 * full shift relative to M1_cal_R0;
    # two-sided bracketed parameters (g'_ND, 133Cs pair_scale) use 0.5 * span.
    sys_2p2h_rb_kq = model_diff("M2_imsrg_cal_R0", "M1_cal_R0", ("87Rb", "K_q"))
    sys_2p2h_cs_kq = model_diff("M2_imsrg_cal_R0", "M1_cal_R0", ("133Cs", "K_q"))
    sys_2p2h_rb_ks = model_diff("M2_imsrg_cal_R0", "M1_cal_R0", ("87Rb", "K_s"))
    sys_2p2h_cs_ks = model_diff("M2_imsrg_cal_R0", "M1_cal_R0", ("133Cs", "K_s"))
    sys_reg_rb_kq = model_diff("M1_cal_R10", "M1_cal_R0", ("87Rb", "K_q"))
    sys_reg_cs_kq = model_diff("M1_cal_R10", "M1_cal_R0", ("133Cs", "K_q"))
    sys_reg_rb_ks = model_diff("M1_cal_R10", "M1_cal_R0", ("87Rb", "K_s"))
    sys_reg_cs_ks = model_diff("M1_cal_R10", "M1_cal_R0", ("133Cs", "K_s"))
    sys_pair_rb_kq = model_diff("M0_untuned_R0", "M1_sharp87_R0", ("87Rb", "K_q"))
    sys_pair_rb_ks = model_diff("M0_untuned_R0", "M1_sharp87_R0", ("87Rb", "K_s"))
    sys_bcs2_cs_kq = model_diff("M1_bcs2bc_R0", "M0_untuned_R0", ("133Cs", "K_q"))
    sys_bcs2_rb_kq = model_diff("M1_bcs2bc_R0", "M0_untuned_R0", ("87Rb", "K_q"))
    sys_gpND_rb_kq = 0.5 * model_diff("M_gpND065_R0", "M_gpND035_R0", ("87Rb", "K_q"))
    sys_gpND_cs_kq = 0.5 * model_diff("M_gpND065_R0", "M_gpND035_R0", ("133Cs", "K_q"))
    sys_gpND_rb_ks = 0.5 * model_diff("M_gpND065_R0", "M_gpND035_R0", ("87Rb", "K_s"))
    sys_gpND_cs_ks = 0.5 * model_diff("M_gpND065_R0", "M_gpND035_R0", ("133Cs", "K_s"))

    # Full-envelope radius-prescription systematic: full distance from M1_cal_R0 to the
    # farthest alternative in {M_R_aws_V0fix2, M_R_hom_Vso2} for each nucleus.
    r_alts = ("M_R_aws_V0fix2", "M_R_hom_Vso2")
    sys_Rpr_rb_kq = max((model_diff(ma, "M1_cal_R0", ("87Rb", "K_q")) for ma in r_alts), key=abs)
    sys_Rpr_cs_kq = max((model_diff(ma, "M1_cal_R0", ("133Cs", "K_q")) for ma in r_alts), key=abs)
    sys_Rpr_rb_ks = max((model_diff(ma, "M1_cal_R0", ("87Rb", "K_s")) for ma in r_alts), key=abs)
    sys_Rpr_cs_ks = max((model_diff(ma, "M1_cal_R0", ("133Cs", "K_s")) for ma in r_alts), key=abs)
    # Also retain single-alternative distance to M_R_aws_V0fix2 for explicit sensitivity comparison:
    sys_Rpr_aws_rb_kq = model_diff("M_R_aws_V0fix2", "M1_cal_R0", ("87Rb", "K_q"))
    sys_Rpr_aws_cs_kq = model_diff("M_R_aws_V0fix2", "M1_cal_R0", ("133Cs", "K_q"))

    # Decoupled BCS occupation-rearrangement systematic (full shift on primary M1_cal_R0):
    sys_bcsr_rb_kq = bcs_diag["primary_M1_cal_R0"]["87Rb"]["delta_K_q"]
    sys_bcsr_cs_kq = bcs_diag["primary_M1_cal_R0"]["133Cs"]["delta_K_q"]
    sys_bcsr_rb_ks = bcs_diag["primary_M1_cal_R0"]["87Rb"]["delta_K_s"]
    sys_bcsr_cs_ks = bcs_diag["primary_M1_cal_R0"]["133Cs"]["delta_K_s"]

    # N3LO 2BC truncation (25% of 2BC K_q/K_s derivative contribution!)
    def two_b_deriv_q(e):
        return sum((e["J"][k]["2b_int"] + e["J"][k]["2b_S"] + e["J"][k]["2b_D"]) * K_q_central[k] for k in K_q_central)
    def two_b_deriv_s(e):
        return sum((e["J"][k]["2b_int"] + e["J"][k]["2b_S"] + e["J"][k]["2b_D"]) * K_s_central[k] for k in K_s_central)
    n3lo_rb_kq = 0.25 * two_b_deriv_q(models_out[primary_key]["87Rb"])
    n3lo_cs_kq = 0.25 * two_b_deriv_q(models_out[primary_key]["133Cs"])
    n3lo_rb_ks = 0.25 * two_b_deriv_s(models_out[primary_key]["87Rb"])
    n3lo_cs_ks = 0.25 * two_b_deriv_s(models_out[primary_key]["133Cs"])

    # Also compute pairing-gap magnitude sensitivity for 133Cs directly (pair_scale 0.5 vs 1.5)
    c_cs_p05 = base_cfg("133Cs", 55, 78, True, "0g7/2", pair_scale=0.5)
    c_cs_p15 = base_cfg("133Cs", 55, 78, True, "0g7/2", pair_scale=1.5)
    _, J_cs05, _ = compute_jacobian(c_cs_p05, r_g, dr, w_r)
    _, J_cs15, _ = compute_jacobian(c_cs_p15, r_g, dr, w_r)
    sys_pair_cs_kq = 0.5 * (combine_K(J_cs15, K_q_central)[0] - combine_K(J_cs05, K_q_central)[0])
    sys_pair_cs_ks = 0.5 * (combine_K(J_cs15, K_s_central)[0] - combine_K(J_cs05, K_s_central)[0])

    # Build MC draws (with correlated nucleon g_p, g_n via mild anti-correlation rho=-0.3 from isovector pion loop!)
    sig_q = {
        "g_p": kp_q_err, "g_n": kn_q_err,
        "m_pi": K_pi_q_err, "f_pi": K_Fpi_q_err, "g_A": K_gA_q_err,
        "m_rho": K_rho_q_err, "M_N": K_N_q_err, "M_Delta": K_Delta_q_err,
        "R_scale": K_R_q_err, "Vso_scale": K_Vso_q_err,
        "g_SR": K_gSR_q_err, "gp_SR": K_gpSR_q_err,
        "delta_gl_IV": 0.0, "R_reg": 0.0,
    }
    sig_s = {
        "g_p": kp_s_err, "g_n": kn_s_err,
        "m_pi": K_pi_s_err, "f_pi": K_Fpi_s_err, "g_A": K_gA_s_err,
        "m_rho": K_rho_s_err, "M_N": K_N_s_err, "M_Delta": K_Delta_s_err,
        "R_scale": K_R_s_err, "Vso_scale": K_Vso_s_err,
        "g_SR": K_gSR_s_err, "gp_SR": K_gpSR_s_err,
        "delta_gl_IV": 0.0, "R_reg": 0.0,
    }
    pkeys = list(K_q_central.keys())
    rho_pn_q = -0.30  # shared isovector pion cloud in (g_p, g_n)
    cov_pn_q = np.array([[kp_q_err**2, rho_pn_q * kp_q_err * kn_q_err],
                         [rho_pn_q * kp_q_err * kn_q_err, kn_q_err**2]])
    L_pn = np.linalg.cholesky(cov_pn_q)
    z_pn = np.vstack([_anti_std(), _anti_std()])  # (2, N_MC), exact zero mean
    pn_dev = L_pn @ z_pn

    draws_q = {k: K_q_central[k] + sig_q[k] * _anti_std() for k in pkeys}
    draws_q["g_p"] = kp_q_run + pn_dev[0]
    draws_q["g_n"] = kn_q_run + pn_dev[1]
    draws_s = {k: K_s_central[k] + sig_s[k] * _anti_std() for k in pkeys}

    # Correlated model-systematic draws (shared nuisance signs between 87Rb & 133Cs)
    z_2p2h = _anti_std()    # 0 -> M1_cal, +1 -> M2_imsrg_cal
    z_reg = _anti_std()     # regulator 0 vs 1 fm
    z_pair = _anti_std()    # BCS pairing / subshell
    z_bcs2 = _anti_std()    # BCS core occ in 2BC
    z_n3lo_rb = _anti_std()
    z_n3lo_cs = _anti_std()
    z_gpND = _anti_std()
    z_Rpr = _anti_std()
    z_bcsr = _anti_std()    # BCS occupation rearrangement

    mc_rb_q = np.zeros(N_MC); mc_cs_q = np.zeros(N_MC)
    mc_rb_s = np.zeros(N_MC); mc_cs_s = np.zeros(N_MC)
    for k in pkeys:
        mc_rb_q += J_rb[k]["tot"] * draws_q[k]
        mc_cs_q += J_cs[k]["tot"] * draws_q[k]
        mc_rb_s += J_rb[k]["tot"] * draws_s[k]
        mc_cs_s += J_cs[k]["tot"] * draws_s[k]

    mc_rb_q_no_bcsr = (mc_rb_q + sys_2p2h_rb_kq * z_2p2h + sys_reg_rb_kq * z_reg
                       + sys_pair_rb_kq * z_pair + sys_bcs2_rb_kq * z_bcs2
                       + sys_gpND_rb_kq * z_gpND + sys_Rpr_rb_kq * z_Rpr + n3lo_rb_kq * z_n3lo_rb)
    mc_cs_q_no_bcsr = (mc_cs_q + sys_2p2h_cs_kq * z_2p2h + sys_reg_cs_kq * z_reg
                       + sys_pair_cs_kq * z_pair + sys_bcs2_cs_kq * z_bcs2
                       + sys_gpND_cs_kq * z_gpND + sys_Rpr_cs_kq * z_Rpr + n3lo_cs_kq * z_n3lo_cs)

    mc_rb_q_sys = mc_rb_q_no_bcsr + sys_bcsr_rb_kq * z_bcsr
    mc_cs_q_sys = mc_cs_q_no_bcsr + sys_bcsr_cs_kq * z_bcsr
    mc_rb_s_sys = (mc_rb_s + sys_2p2h_rb_ks * z_2p2h + sys_reg_rb_ks * z_reg
                   + sys_pair_rb_ks * z_pair + sys_gpND_rb_ks * z_gpND
                   + sys_Rpr_rb_ks * z_Rpr + n3lo_rb_ks * z_n3lo_rb + sys_bcsr_rb_ks * z_bcsr)
    mc_cs_s_sys = (mc_cs_s + sys_2p2h_cs_ks * z_2p2h + sys_reg_cs_ks * z_reg
                   + sys_pair_cs_ks * z_pair + sys_gpND_cs_ks * z_gpND
                   + sys_Rpr_cs_ks * z_Rpr + n3lo_cs_ks * z_n3lo_cs + sys_bcsr_cs_ks * z_bcsr)

    mc_rb_qs = mc_rb_q_sys + mc_rb_s_sys
    mc_cs_qs = mc_cs_q_sys + mc_cs_s_sys
    mc_dkq = mc_rb_q_sys - mc_cs_q_sys
    mc_dkqs = mc_rb_qs - mc_cs_qs

    # Also compute fixed-magneton K_q^fix = K_q^run - K_N^q (correlated with M_N draw!)
    mc_rb_q_fix = mc_rb_q_sys - draws_q["M_N"]
    mc_cs_q_fix = mc_cs_q_sys - draws_q["M_N"]
    mc_rb_s_fix = mc_rb_s_sys - draws_s["M_N"]
    mc_cs_s_fix = mc_cs_s_sys - draws_s["M_N"]
    mc_rb_qs_fix = mc_rb_q_fix + mc_rb_s_fix
    mc_cs_qs_fix = mc_cs_q_fix + mc_cs_s_fix

    # Explicit sensitivity checks (aws-only full distance before/after bcs_rearr, and midpoint M1/aws):
    mc_rb_q_aws_nobcsr = (mc_rb_q + sys_2p2h_rb_kq * z_2p2h + sys_reg_rb_kq * z_reg
                          + sys_pair_rb_kq * z_pair + sys_bcs2_rb_kq * z_bcs2
                          + sys_gpND_rb_kq * z_gpND + sys_Rpr_aws_rb_kq * z_Rpr + n3lo_rb_kq * z_n3lo_rb)
    mc_cs_q_aws_nobcsr = (mc_cs_q + sys_2p2h_cs_kq * z_2p2h + sys_reg_cs_kq * z_reg
                          + sys_pair_cs_kq * z_pair + sys_bcs2_cs_kq * z_bcs2
                          + sys_gpND_cs_kq * z_gpND + sys_Rpr_aws_cs_kq * z_Rpr + n3lo_cs_kq * z_n3lo_cs)
    J_rb_aws = models_out["M_R_aws_V0fix2"]["87Rb"]["J"]
    J_cs_aws = models_out["M_R_aws_V0fix2"]["133Cs"]["J"]
    mc_rb_q_mid_p = sum(0.5 * (J_rb[k]["tot"] + J_rb_aws[k]["tot"]) * draws_q[k] for k in pkeys)
    mc_cs_q_mid_p = sum(0.5 * (J_cs[k]["tot"] + J_cs_aws[k]["tot"]) * draws_q[k] for k in pkeys)
    mc_rb_s_mid_p = sum(0.5 * (J_rb[k]["tot"] + J_rb_aws[k]["tot"]) * draws_s[k] for k in pkeys)
    mc_cs_s_mid_p = sum(0.5 * (J_cs[k]["tot"] + J_cs_aws[k]["tot"]) * draws_s[k] for k in pkeys)
    # Include multiplicative cross-term 0.5*(J_R_aws - J_R_M1) * draws_q[R_scale] via z_Rpr!
    dJR_rb_half = 0.5 * (J_rb_aws["R_scale"]["tot"] - J_rb["R_scale"]["tot"])
    dJR_cs_half = 0.5 * (J_cs_aws["R_scale"]["tot"] - J_cs["R_scale"]["tot"])
    mc_rb_q_mid = (mc_rb_q_mid_p + dJR_rb_half * draws_q["R_scale"] * z_Rpr
                   + sys_2p2h_rb_kq * z_2p2h + sys_reg_rb_kq * z_reg
                   + sys_pair_rb_kq * z_pair + sys_bcs2_rb_kq * z_bcs2
                   + sys_gpND_rb_kq * z_gpND + n3lo_rb_kq * z_n3lo_rb + sys_bcsr_rb_kq * z_bcsr)
    mc_cs_q_mid = (mc_cs_q_mid_p + dJR_cs_half * draws_q["R_scale"] * z_Rpr
                   + sys_2p2h_cs_kq * z_2p2h + sys_reg_cs_kq * z_reg
                   + sys_pair_cs_kq * z_pair + sys_bcs2_cs_kq * z_bcs2
                   + sys_gpND_cs_kq * z_gpND + n3lo_cs_kq * z_n3lo_cs + sys_bcsr_cs_kq * z_bcsr)
    mc_rb_s_mid = (mc_rb_s_mid_p + dJR_rb_half * draws_s["R_scale"] * z_Rpr
                   + sys_2p2h_rb_ks * z_2p2h + sys_reg_rb_ks * z_reg
                   + sys_pair_rb_ks * z_pair + sys_gpND_rb_ks * z_gpND
                   + n3lo_rb_ks * z_n3lo_rb + sys_bcsr_rb_ks * z_bcsr)
    mc_cs_s_mid = (mc_cs_s_mid_p + dJR_cs_half * draws_s["R_scale"] * z_Rpr
                   + sys_2p2h_cs_ks * z_2p2h + sys_reg_cs_ks * z_reg
                   + sys_pair_cs_ks * z_pair + sys_gpND_cs_ks * z_gpND
                   + n3lo_cs_ks * z_n3lo_cs + sys_bcsr_cs_ks * z_bcsr)

    def stats(arr):
        q16, q50, q84 = np.percentile(arr, [15.865, 50.0, 84.135])
        return {"mean": float(np.mean(arr)), "std": float(np.std(arr)),
                "median": float(q50), "p16": float(q16), "p84": float(q84)}

    mc_summary = {
        "87Rb_K_q_run": stats(mc_rb_q_sys),
        "87Rb_K_s_run": stats(mc_rb_s_sys),
        "87Rb_K_qs_run": stats(mc_rb_qs),
        "133Cs_K_q_run": stats(mc_cs_q_sys),
        "133Cs_K_s_run": stats(mc_cs_s_sys),
        "133Cs_K_qs_run": stats(mc_cs_qs),
        "dKq_Rb_minus_Cs": stats(mc_dkq),
        "dKqs_Rb_minus_Cs": stats(mc_dkqs),
        "87Rb_K_q_fix": stats(mc_rb_q_fix),
        "87Rb_K_s_fix": stats(mc_rb_s_fix),
        "87Rb_K_qs_fix": stats(mc_rb_qs_fix),
        "133Cs_K_q_fix": stats(mc_cs_q_fix),
        "133Cs_K_s_fix": stats(mc_cs_s_fix),
        "133Cs_K_qs_fix": stats(mc_cs_qs_fix),
        "87Rb_K_q_run_param_only": stats(mc_rb_q),
        "133Cs_K_q_run_param_only": stats(mc_cs_q),
    }

    mc_rb_s_nobcsr = mc_rb_s_sys - sys_bcsr_rb_ks * z_bcsr
    mc_cs_s_nobcsr = mc_cs_s_sys - sys_bcsr_cs_ks * z_bcsr
    mc_rb_q_aws_withbcsr = mc_rb_q_aws_nobcsr + sys_bcsr_rb_kq * z_bcsr
    mc_cs_q_aws_withbcsr = mc_cs_q_aws_nobcsr + sys_bcsr_cs_kq * z_bcsr

    # Equal-weight mixture distributions over (a) 3 radius prescriptions (fixed v2) and
    # (b) all 6 (radius_mode x {fix_v2, free_v2}) models, drawing each model's own exact
    # Jacobian jointly with K_R^q and all other parameters/systematics (independent RNG).
    rng_mix = np.random.default_rng(20261226)
    N_PER_MIX = 10000
    rmode_for_m = {
        "M1_cal_R0": "homothetic_fixed_dEls",
        "M_R_aws_V0fix2": "fixed_aws_V0fix_Vso2",
        "M_R_hom_Vso2": "homothetic_Vso2",
    }

    def _run_mixture(model_bcs_pairs):
        rb_q_l, cs_q_l, rb_s_l, cs_s_l = [], [], [], []
        for mn, bcs_m in model_bcs_pairs:
            Jrb_m = models_out[mn]["87Rb"]["J"]
            Jcs_m = models_out[mn]["133Cs"]["J"] if bcs_m == "fix" else J_cs_free_ps1[rmode_for_m[mn]]
            dq_m = {k: rng_mix.normal(K_q_central[k], sig_q[k], N_PER_MIX) for k in pkeys}
            pn_m = L_pn @ rng_mix.normal(0.0, 1.0, (2, N_PER_MIX))
            dq_m["g_p"] = kp_q_run + pn_m[0]
            dq_m["g_n"] = kn_q_run + pn_m[1]
            ds_m = {k: rng_mix.normal(K_s_central[k], sig_s[k], N_PER_MIX) for k in pkeys}
            z2, zr, zp, zb2, zg, zn1, zn2 = [rng_mix.normal(0.0, 1.0, N_PER_MIX) for _ in range(7)]
            rbq_m = (sum(Jrb_m[k]["tot"] * dq_m[k] for k in pkeys)
                     + sys_2p2h_rb_kq * z2 + sys_reg_rb_kq * zr + sys_pair_rb_kq * zp
                     + sys_bcs2_rb_kq * zb2 + sys_gpND_rb_kq * zg + n3lo_rb_kq * zn1)
            csq_m = (sum(Jcs_m[k]["tot"] * dq_m[k] for k in pkeys)
                     + sys_2p2h_cs_kq * z2 + sys_reg_cs_kq * zr + sys_pair_cs_kq * zp
                     + sys_bcs2_cs_kq * zb2 + sys_gpND_cs_kq * zg + n3lo_cs_kq * zn2)
            rbs_m = (sum(Jrb_m[k]["tot"] * ds_m[k] for k in pkeys)
                     + sys_2p2h_rb_ks * z2 + sys_reg_rb_ks * zr + sys_pair_rb_ks * zp
                     + sys_gpND_rb_ks * zg + n3lo_rb_ks * zn1)
            css_m = (sum(Jcs_m[k]["tot"] * ds_m[k] for k in pkeys)
                     + sys_2p2h_cs_ks * z2 + sys_reg_cs_ks * zr + sys_pair_cs_ks * zp
                     + sys_gpND_cs_ks * zg + n3lo_cs_ks * zn2)
            rb_q_l.append(rbq_m); cs_q_l.append(csq_m)
            rb_s_l.append(rbs_m); cs_s_l.append(css_m)
        rbq_a = np.concatenate(rb_q_l); csq_a = np.concatenate(cs_q_l)
        rbs_a = np.concatenate(rb_s_l); css_a = np.concatenate(cs_s_l)
        return {
            "87Rb_K_q_run": stats(rbq_a),
            "87Rb_K_qs_run": stats(rbq_a + rbs_a),
            "133Cs_K_q_run": stats(csq_a),
            "133Cs_K_qs_run": stats(csq_a + css_a),
            "dKq_Rb_minus_Cs": stats(rbq_a - csq_a),
            "dKqs_Rb_minus_Cs": stats((rbq_a + rbs_a) - (csq_a + css_a)),
        }

    uncertainty_variants = {
        "full_dist_aws_only_no_bcs_rearr": {
            "87Rb_K_q_run": stats(mc_rb_q_aws_nobcsr),
            "87Rb_K_qs_run": stats(mc_rb_q_aws_nobcsr + mc_rb_s_nobcsr),
            "133Cs_K_q_run": stats(mc_cs_q_aws_nobcsr),
            "133Cs_K_qs_run": stats(mc_cs_q_aws_nobcsr + mc_cs_s_nobcsr),
            "dKq_Rb_minus_Cs": stats(mc_rb_q_aws_nobcsr - mc_cs_q_aws_nobcsr),
            "dKqs_Rb_minus_Cs": stats((mc_rb_q_aws_nobcsr + mc_rb_s_nobcsr) - (mc_cs_q_aws_nobcsr + mc_cs_s_nobcsr)),
        },
        "full_dist_aws_only_with_bcs_rearr": {
            "87Rb_K_q_run": stats(mc_rb_q_aws_withbcsr),
            "87Rb_K_qs_run": stats(mc_rb_q_aws_withbcsr + mc_rb_s_sys),
            "133Cs_K_q_run": stats(mc_cs_q_aws_withbcsr),
            "133Cs_K_qs_run": stats(mc_cs_q_aws_withbcsr + mc_cs_s_sys),
            "dKq_Rb_minus_Cs": stats(mc_rb_q_aws_withbcsr - mc_cs_q_aws_withbcsr),
            "dKqs_Rb_minus_Cs": stats((mc_rb_q_aws_withbcsr + mc_rb_s_sys) - (mc_cs_q_aws_withbcsr + mc_cs_s_sys)),
        },
        "full_env_no_bcs_rearr": {
            "87Rb_K_q_run": stats(mc_rb_q_no_bcsr),
            "87Rb_K_qs_run": stats(mc_rb_q_no_bcsr + mc_rb_s_nobcsr),
            "133Cs_K_q_run": stats(mc_cs_q_no_bcsr),
            "133Cs_K_qs_run": stats(mc_cs_q_no_bcsr + mc_cs_s_nobcsr),
            "dKq_Rb_minus_Cs": stats(mc_rb_q_no_bcsr - mc_cs_q_no_bcsr),
            "dKqs_Rb_minus_Cs": stats((mc_rb_q_no_bcsr + mc_rb_s_nobcsr) - (mc_cs_q_no_bcsr + mc_cs_s_nobcsr)),
        },
        "midpoint_M1_aws_with_bcs_rearr": {
            "87Rb_K_q_run": stats(mc_rb_q_mid),
            "87Rb_K_qs_run": stats(mc_rb_q_mid + mc_rb_s_mid),
            "133Cs_K_q_run": stats(mc_cs_q_mid),
            "133Cs_K_qs_run": stats(mc_cs_q_mid + mc_cs_s_mid),
            "dKq_Rb_minus_Cs": stats(mc_rb_q_mid - mc_cs_q_mid),
            "dKqs_Rb_minus_Cs": stats((mc_rb_q_mid + mc_rb_s_mid) - (mc_cs_q_mid + mc_cs_s_mid)),
        },
        "equal_weight_3model_mixture_fix_v2": _run_mixture([
            ("M1_cal_R0", "fix"), ("M_R_aws_V0fix2", "fix"), ("M_R_hom_Vso2", "fix"),
        ]),
        "equal_weight_6model_mixture": _run_mixture([
            ("M1_cal_R0", "fix"), ("M_R_aws_V0fix2", "fix"), ("M_R_hom_Vso2", "fix"),
            ("M1_cal_R0", "free"), ("M_R_aws_V0fix2", "free"), ("M_R_hom_Vso2", "free"),
        ]),
    }

    print(f"\n=== [8] FINAL RESULTS (Running mu_N, Primary: M1_cal_R0 + Full MC Error Budget, N={N_MC}) ===")
    for k in ("87Rb_K_q_run", "87Rb_K_s_run", "87Rb_K_qs_run",
              "133Cs_K_q_run", "133Cs_K_s_run", "133Cs_K_qs_run",
              "dKq_Rb_minus_Cs", "dKqs_Rb_minus_Cs",
              "87Rb_K_q_fix", "87Rb_K_s_fix", "87Rb_K_qs_fix",
              "133Cs_K_q_fix", "133Cs_K_s_fix", "133Cs_K_qs_fix"):
        s = mc_summary[k]
        print(f"  {k:18s}: {s['mean']:+.4f} +/- {s['std']:.4f}  [68% CI: {s['p16']:+.4f}, {s['p84']:+.4f}]")

    print("\n  Uncertainty-prescription cross-checks:")
    for vtag, vdict in uncertainty_variants.items():
        print(f"    [{vtag}]")
        for kk, ss in vdict.items():
            print(f"      {kk:18s}: {ss['mean']:+.4f} +/- {ss['std']:.4f}")

    # Variance budget breakdown (individual 1-sigma contributions)
    print("\n=== [9] Variance Budget Breakdown (1-sigma contributions to K_q, K_s, and dK_q) ===")
    vbud = {}
    for lbl, J, sys_2p2h_q, sys_reg_q, sys_pair_q, sys_bcs2_q, sys_gpND_q, sys_Rpr_q, sys_bcsr_q, sys_n3lo_q, sys_2p2h_s, sys_reg_s, sys_pair_s, sys_gpND_s, sys_Rpr_s, sys_bcsr_s, sys_n3lo_s in [
        ("87Rb", J_rb, sys_2p2h_rb_kq, sys_reg_rb_kq, sys_pair_rb_kq, sys_bcs2_rb_kq, sys_gpND_rb_kq, sys_Rpr_rb_kq, sys_bcsr_rb_kq, n3lo_rb_kq,
         sys_2p2h_rb_ks, sys_reg_rb_ks, sys_pair_rb_ks, sys_gpND_rb_ks, sys_Rpr_rb_ks, sys_bcsr_rb_ks, n3lo_rb_ks),
        ("133Cs", J_cs, sys_2p2h_cs_kq, sys_reg_cs_kq, sys_pair_cs_kq, sys_bcs2_cs_kq, sys_gpND_cs_kq, sys_Rpr_cs_kq, sys_bcsr_cs_kq, n3lo_cs_kq,
         sys_2p2h_cs_ks, sys_reg_cs_ks, sys_pair_cs_ks, sys_gpND_cs_ks, sys_Rpr_cs_ks, sys_bcsr_cs_ks, n3lo_cs_ks),
    ]:
        items_q = {k: abs(J[k]["tot"] * sig_q[k]) for k in pkeys if sig_q[k] > 0}
        items_q.update({
            "sys_2p2h_IMSRG": abs(sys_2p2h_q),
            "sys_R_reg": abs(sys_reg_q),
            "sys_pairing": abs(sys_pair_q),
            "sys_bcs_2bc": abs(sys_bcs2_q),
            "sys_gpND": abs(sys_gpND_q),
            "sys_R_prescr": abs(sys_Rpr_q),
            "sys_bcs_rearr": abs(sys_bcsr_q),
            "sys_N3LO_2bc": abs(sys_n3lo_q),
        })
        items_s = {k: abs(J[k]["tot"] * sig_s[k]) for k in pkeys if sig_s[k] > 0}
        items_s.update({
            "sys_2p2h_IMSRG": abs(sys_2p2h_s),
            "sys_R_reg": abs(sys_reg_s),
            "sys_pairing": abs(sys_pair_s),
            "sys_gpND": abs(sys_gpND_s),
            "sys_R_prescr": abs(sys_Rpr_s),
            "sys_bcs_rearr": abs(sys_bcsr_s),
            "sys_N3LO_2bc": abs(sys_n3lo_s),
        })
        # Exact analytic standard deviation including rho(g_p, g_n) = -0.30:
        cov_pn_term = 2.0 * rho_pn_q * J["g_p"]["tot"] * sig_q["g_p"] * J["g_n"]["tot"] * sig_q["g_n"]
        tot_q = math.sqrt(sum(v * v for v in items_q.values()))
        tot_q_exact = math.sqrt(sum(v * v for v in items_q.values()) + cov_pn_term)
        tot_s = math.sqrt(sum(v * v for v in items_s.values()))
        vbud[lbl] = {"K_q": items_q, "K_s": items_s, "quad_sum_q": tot_q,
                     "analytic_std_q": tot_q_exact, "quad_sum_s": tot_s}
        top_q = sorted(items_q.items(), key=lambda x: -x[1])[:9]
        top_s = sorted(items_s.items(), key=lambda x: -x[1])[:6]
        print(f"  {lbl:5s} K_q (quad={tot_q:.4f}, exact={tot_q_exact:.4f}): " + ", ".join(f"{k}={v:.4f}" for k, v in top_q))
        print(f"  {lbl:5s} K_s (quad={tot_s:.4f}): " + ", ".join(f"{k}={v:.4f}" for k, v in top_s))

    # Also build exact variance budget for dK_q = K_q(87Rb) - K_q(133Cs):
    items_dkq = {k: abs((J_rb[k]["tot"] - J_cs[k]["tot"]) * sig_q[k]) for k in pkeys if sig_q[k] > 0}
    items_dkq.update({
        "sys_2p2h_IMSRG": abs(sys_2p2h_rb_kq - sys_2p2h_cs_kq),
        "sys_R_reg": abs(sys_reg_rb_kq - sys_reg_cs_kq),
        "sys_pairing": abs(sys_pair_rb_kq - sys_pair_cs_kq),
        "sys_bcs_2bc": abs(sys_bcs2_rb_kq - sys_bcs2_cs_kq),
        "sys_gpND": abs(sys_gpND_rb_kq - sys_gpND_cs_kq),
        "sys_R_prescr": abs(sys_Rpr_rb_kq - sys_Rpr_cs_kq),
        "sys_bcs_rearr": abs(sys_bcsr_rb_kq - sys_bcsr_cs_kq),
        "sys_N3LO_2bc": math.hypot(n3lo_rb_kq, n3lo_cs_kq),
    })
    cov_pn_dkq = 2.0 * rho_pn_q * (J_rb["g_p"]["tot"] - J_cs["g_p"]["tot"]) * sig_q["g_p"] * (J_rb["g_n"]["tot"] - J_cs["g_n"]["tot"]) * sig_q["g_n"]
    tot_dkq_exact = math.sqrt(sum(v * v for v in items_dkq.values()) + cov_pn_dkq)
    vbud["dKq_Rb_minus_Cs"] = {"K_q": items_dkq, "quad_sum_q": math.sqrt(sum(v * v for v in items_dkq.values())), "analytic_std_q": tot_dkq_exact}
    top_dkq = sorted(items_dkq.items(), key=lambda x: -x[1])[:8]
    print(f"  Rb-Cs dKq (exact={tot_dkq_exact:.4f}): " + ", ".join(f"{k}={v:.4f}" for k, v in top_dkq))

    # =========================================================================
    # 10. Linearization Cross-Check: 6 random FULL nonlinear parameter draws
    # =========================================================================
    print("\n=== [10] Linearization vs Full Nonlinear Evaluation Check (6 random draws, 87Rb & 133Cs fix/free v2) ===")
    lin_max_err = 0.0
    lin_max_err_cs = 0.0
    lin_max_err_cs_free = 0.0
    b0_rb = eval_full_nucleus(models_out[primary_key]["87Rb"]["cfg"], r_g, dr, w_r, ker=ker_r0, return_decomp=True)
    b0_cs = eval_full_nucleus(models_out[primary_key]["133Cs"]["cfg"], r_g, dr, w_r, ker=ker_r0, return_decomp=True)
    kq_cs_free_0 = bcs_diag["primary_M1_cal_R0"]["133Cs"]["K_q_free_v2"]
    for idx in range(6):
        c_rb = dict(models_out[primary_key]["87Rb"]["cfg"])
        c_cs = dict(models_out[primary_key]["133Cs"]["cfg"])
        # Perturb (g_p, g_n, m_pi, f_pi, g_A, M_N, Vso_scale, m_rho, M_Delta) simultaneously
        # (Use homothetic_fixed_dEls with fixed_v2 and free_v2 to match primary Jacobians!)
        eps_s = rng.normal(0.0, 0.02)  # 2% step in X_q (large!)
        for k in ("g_p", "g_n", "m_pi", "f_pi", "g_A", "m_rho", "M_N", "M_Delta", "Vso_scale"):
            c_rb[k] *= math.exp(K_q_central[k] * eps_s)
            c_cs[k] *= math.exp(K_q_central[k] * eps_s)
        lam_R = math.exp(K_q_central["R_scale"] * eps_s)
        c_rb.update(R_scale=lam_R, a_ws=c_rb["a_ws"]*lam_R, V0_scale=lam_R**(-2), r0_so_scale=1.0,
                    Vso_scale=c_rb["Vso_scale"]*(lam_R**4), c0_scale=lam_R, rho0_scale=lam_R**(-3))
        c_cs.update(R_scale=lam_R, a_ws=c_cs["a_ws"]*lam_R, V0_scale=lam_R**(-2), r0_so_scale=1.0,
                    Vso_scale=c_cs["Vso_scale"]*(lam_R**4), c0_scale=lam_R, rho0_scale=lam_R**(-3))
        ker_d = get_ker(r_g, w_r, c_rb["m_pi"], c_rb["f_pi"], c_rb["g_A"], c_rb["M_N"], 0.0)
        mu_rb_nl = eval_full_nucleus(c_rb, r_g, dr, w_r, ker=ker_d,
                                     fixed_v2_p=b0_rb["r1"]["v2_p"], fixed_v2_n=b0_rb["r1"]["v2_n"])["mu_tot"]
        mu_cs_nl = eval_full_nucleus(c_cs, r_g, dr, w_r, ker=ker_d,
                                     fixed_v2_p=b0_cs["r1"]["v2_p"], fixed_v2_n=b0_cs["r1"]["v2_n"])["mu_tot"]
        mu_cs_nl_free = eval_full_nucleus(c_cs, r_g, dr, w_r, ker=ker_d,
                                          fixed_v2_p=None, fixed_v2_n=None)["mu_tot"]
        mu_rb_0 = models_out[primary_key]["87Rb"]["mu_tot"]
        mu_cs_0 = models_out[primary_key]["133Cs"]["mu_tot"]
        mu_rb_lin = mu_rb_0 * math.exp(models_out[primary_key]["87Rb"]["K_q"] * eps_s)
        mu_cs_lin = mu_cs_0 * math.exp(models_out[primary_key]["133Cs"]["K_q"] * eps_s)
        mu_cs_lin_free = mu_cs_0 * math.exp(kq_cs_free_0 * eps_s)
        err = abs(mu_rb_nl - mu_rb_lin) / mu_rb_0
        err_cs = abs(mu_cs_nl - mu_cs_lin) / mu_cs_0
        err_cs_free = abs(mu_cs_nl_free - mu_cs_lin_free) / mu_cs_0
        lin_max_err = max(lin_max_err, err)
        lin_max_err_cs = max(lin_max_err_cs, err_cs)
        lin_max_err_cs_free = max(lin_max_err_cs_free, err_cs_free)
        if idx < 3:
            print(f"  draw {idx} (eps={eps_s:+.4f}): Rb={err:.2e}, Cs_fix={err_cs:.2e}, Cs_free={err_cs_free:.2e}")
    print(f"  Max relative linearization error across 6 draws: 87Rb={lin_max_err:.2e}, 133Cs(fix)={lin_max_err_cs:.2e}, 133Cs(free)={lin_max_err_cs_free:.2e}")

    # k_hq = k_hr * K_R_q; Dinh 2009 used K_R_q = 0.30 -> -0.003 (87Rb), -0.007 (133Cs)
    bw_add = {
        "87Rb":  {"k_hr_dinh09": -0.0096, "k_hq_ours": -0.0096 * K_R_q, "k_hq_err": 0.0096 * K_R_q_err},
        "133Cs": {"k_hr_dinh09": -0.0242, "k_hq_ours": -0.0242 * K_R_q, "k_hq_err": 0.0242 * K_R_q_err},
    }
    print("\n=== [11] Atomic Bohr-Weisskopf Hyperfine Clock Addendum (separate from nuclear g) ===")
    for name in ("87Rb", "133Cs"):
        print(f"  {name:5s}: k_hq = {bw_add[name]['k_hq_ours']:+.4f} +/- {bw_add[name]['k_hq_err']:.4f} (Dinh 2009: {bw_add[name]['k_hr_dinh09']*0.3:+.4f})")

    # Save concise JSON summary (drop large nested cfg dicts if redundant)
    out = {
        "primary_model": primary_key,
        "bcs_rearrangement_diagnostic": bcs_diag,
        "radius_physics_diagnostics": radius_phys_diag,
        "conventions": {
            "primary": "running nuclear magneton mu_N = e hbar / (2 M_N(X_q, X_s) c), g = mu / (I mu_N)",
            "fixed_relation": "K^{fix} = K^{run} - K_N",
            "K_N_q": [K_N_q, K_N_q_err],
            "K_N_s": [K_N_s, K_N_s_err],
            "CLS_trM_correction": f"K_q = dln(mu)/dln(m_q)|_trM + {traj_fac:.4f} * K_s",
        },
        "euler_check": {"87Rb": eu_rb, "133Cs": eu_cs},
        "fd_step_check": fd_checks,
        "linearization_max_rel_err": lin_max_err,
        "linearization_max_rel_err_133Cs": lin_max_err_cs,
        "linearization_max_rel_err_133Cs_free_v2": lin_max_err_cs_free,
        "miyagi_rms_vs_exp": {"M0_untuned": rms_m0, "M2_imsrg": rms_m2},
        "inputs_K_q": {k: [K_q_central[k], sig_q[k]] for k in pkeys},
        "inputs_K_s": {k: [K_s_central[k], sig_s[k]] for k in pkeys},
        "models": {
            m: {
                "dKq_Rb_minus_Cs": v["dKq_Rb_minus_Cs"],
                "dKqs_Rb_minus_Cs": v["dKqs_Rb_minus_Cs"],
                "87Rb": {kk: vv for kk, vv in v["87Rb"].items() if kk != "cfg"},
                "133Cs": {kk: vv for kk, vv in v["133Cs"].items() if kk != "cfg"},
            }
            for m, v in models_out.items()
        },
        "nucleon_schemes": scheme_out,
        "mc_summary": mc_summary,
        "uncertainty_variants": uncertainty_variants,
        "variance_budget": vbud,
        "bohr_weisskopf_addendum": bw_add,
        "ft2006_comparison": {
            "87Rb":  {"A": -0.074, "B_q": -0.046, "B_s": -0.010, "B_qs": -0.056, "C_qs": -0.016, "Dinh09_k": -0.019},
            "133Cs": {"A": +0.127, "B_q": +0.036, "B_s": +0.008, "B_qs": +0.044, "C_qs": +0.009, "Dinh09_k": +0.002},
            "dKq_FT2006_C": -0.025,
            "dKq_Dinh09": -0.021,
        },
        "runtime_sec": time.time() - t0,
    }
    out_path = os.path.join(HERE, "results_summary.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
