"""Comprehensive spherical Skyrme HF+BCS+(Q)RPA study of the 129Xe Schiff moment.

Computes the Schiff-moment response coefficients a_0, a_1, a_2 (in e fm^3,
S = a_0 g gbar_0 + a_1 g gbar_1 + a_2 g gbar_2) for 129Xe (Z=54, N=75, J^pi=1/2^+)
across five standard Skyrme functionals (SkM*, SLy4, SkP, SIII, SkO'), with:
  1. Exact verification of 129Xe IPM (zero-range direct, finite-range direct, finite-range
     direct+exchange) against Flambaum et al. (1986), Dmitriev et al. (2005), and
     Yanase & Shimizu (2020).
  2. Type I / Type II / Type III proton-excitation decomposition (matching Yanase & Shimizu 2020)
     and excitation-energy cumulative sums a_T(E_max) up to 120 MeV.
  3. Full self-consistent 1^- time-even Skyrme QRPA Diagram A (direct + exact exchange,
     decomposed into S_1 = (1/10) r^3 cos(theta) and S_2 = -(1/6) <r^2>_ch r cos(theta)),
     with spurious translational 1^- mode removed.
  4. Full Diagrams B1+B2+B3 (weak one-body core potential W_11 + strong 1^- core polarization,
     direct + exact exchange).
  5. J^pi = 1^+ core spin polarization (Arima-Horie / Landau-Migdal g_0, g_0') of the odd
     2s1/2 neutron, calibrated against the experimental magnetic moment mu(129Xe) = -0.778 mu_N
     (vs Schmidt -1.913 mu_N), and J^pi = 0^- spin-dipole RPA renormalization of W_11 (Diagram C).
  6. 199Hg spherical control comparison against Ban et al. (2010) Table IV & de Jesus & Engel (2005).
  7. Full convergence tables (R_box, h, l_max, E_2qp_cut) with one size beyond the production
     configuration, plus pairing / core-choice (128Xe+2s1/2 vs 130Xe-2s1/2 vs shell-model occ)
     sensitivity scans.

Saves compact JSON results to submission/PC-007179/data/xe129_results.json.
"""
from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from skyrme_hf import HFResult, SKYRME_FORCES, SPState, solve_spherical_hf
from skyrme_rpa import (
    MU_PI_FM,
    TwoQPPair,
    build_1m_pairs,
    build_rpa_matrices,
    solve_rpa_full,
)
from spin_polarization import (
    compute_0m_renormalized_W11,
    compute_1p_spin_polarization,
    compute_vpt_direct_from_s1,
    skyrme_landau_g0,
)
from vpt_operator import (
    compute_core_weak_potential_me,
    compute_diagram_B_vectors,
    compute_vpt_pair_vectors,
)

# Proton valence space orbitals (50 < Z <= 82) for Type I/II/III classification
# Core: Z <= 50 (0s, 0p, 1s0d, 1p0f, 2s1d0g9/2) -> wait: 0g9/2 is core (n=0,l=4,j=9/2)!
# Valence (50-82): 0g7/2, 1d5/2, 1d3/2, 2s1/2, 0h11/2
VALENCE_P_LABELS = {"p:0g7/2", "p:1d5/2", "p:1d3/2", "p:2s1/2", "p:0h11/2"}
CORE_P_LABELS = {
    "p:0s1/2", "p:0p3/2", "p:0p1/2", "p:0d5/2", "p:1s1/2", "p:0d3/2",
    "p:0f7/2", "p:1p3/2", "p:0f5/2", "p:1p1/2", "p:0g9/2",
}


def classify_proton_pair(s1: SPState, s2: SPState) -> str:
    """Classify proton 1p1h transition into Type I (val->above), II (core->val), III (core->above), or other."""
    # Order by energy (lower = hole, higher = particle)
    sh, sp = (s1, s2) if s1.eps <= s2.eps else (s2, s1)
    h_in_c = sh.label in CORE_P_LABELS
    h_in_v = sh.label in VALENCE_P_LABELS
    p_in_v = sp.label in VALENCE_P_LABELS
    p_above = (not (sp.label in CORE_P_LABELS)) and (not p_in_v)
    if h_in_v and p_above:
        return "Type_I"
    if h_in_c and p_in_v:
        return "Type_II"
    if h_in_c and p_above:
        return "Type_III"
    return "Other"


def find_sp_state(hf: HFResult, label: str) -> SPState:
    matches = [s for s in hf.states if s.label == label]
    if not matches:
        raise ValueError(f"State {label} not found in HF spectrum")
    return matches[0]


def get_spurious_index(pairs: List[TwoQPPair], en: np.ndarray, Zp: np.ndarray) -> Tuple[int, float]:
    f_P = np.array([p.P_me for p in pairs])
    B_P = (f_P @ Zp) ** 2
    n_check = min(8, len(en))
    i_sp = int(np.argmax(B_P[:n_check]))
    return i_sp, float(B_P[i_sp] / np.sum(B_P))


def analyze_nucleus(
    Z: int,
    N: int,
    force_name: str,
    val_label: str,
    R_box: float = 20.0,
    h: float = 0.2,
    l_max: int = 8,
    e2qp_cut: float = 100.0,
    Vp: float = 340.0,
    Vn: float = 340.0,
    pairing_type: str = "mixed",
    ecut_pair: float = 5.0,
    custom_occ: Optional[Dict[str, float]] = None,
    use_bcs: bool = True,
    blocked_n: Optional[str] = None,
    blocked_n_label: Optional[str] = None,
    de_min: float = 0.5,
    compute_ex_W11: bool = True,
    compute_spin_pol: bool = True,
    g0_scan: Tuple[Tuple[float, float], ...] = ((0.0, 0.0), (0.0, 0.5), (0.0, 0.65), (0.0, 0.8), (0.0, 1.0), (0.15, 0.65)),
    e_sp_max: float = 160.0,
    max_iter: int = 500,
    mix: float = 0.20,
    do_type_decomp: bool = False,
    do_energy_cum: bool = False,
) -> Dict[str, object]:
    p = SKYRME_FORCES[force_name]
    hf = solve_spherical_hf(
        Z, N, p, R_box=R_box, h=h, l_max=l_max, max_iter=max_iter, mix=mix,
        Vp=Vp if use_bcs else 0.0, Vn=Vn if use_bcs else 0.0,
        pairing_type=pairing_type, ecut_pair=ecut_pair,
        blocked_n=blocked_n,
        e_sp_max=e_sp_max, custom_occ=custom_occ,
    )
    val = find_sp_state(hf, val_label)
    pairs = build_1m_pairs(hf, e2qp_cut=e2qp_cut, use_bcs=use_bcs, blocked_n_label=blocked_n_label)
    ApB, AmB = build_rpa_matrices(hf, pairs, include_coulomb=True, include_J2=True, include_current=True)
    en, Zp, _ = solve_rpa_full(ApB, AmB)
    i_sp, sp_frac = get_spurious_index(pairs, en, Zp)
    mask = np.ones(len(en), dtype=bool)
    mask[i_sp] = False
    spur_cut = max(0.8, abs(float(en[i_sp])) + 0.05)

    f_S = np.array([pr.S_me for pr in pairs])
    f_S1 = np.array([pr.S1_me for pr in pairs])
    f_S2 = np.array([pr.S2_me for pr in pairs])
    S_lam = f_S @ Zp
    S1_lam = f_S1 @ Zp
    S2_lam = f_S2 @ Zp
    e_unp = np.array([pr.e2qp for pr in pairs])

    vpt_zr = compute_vpt_pair_vectors(hf, pairs, val, zero_range=True, include_exchange=False)
    vpt_fr = compute_vpt_pair_vectors(hf, pairs, val, zero_range=False, include_exchange=True)

    # Check consistency of compute_vpt_direct_from_s1 on 2s1/2!
    s1_check_err = None
    if val.l == 0 and val.j2 == 1:
        s_v = (val.u * val.u) / (4.0 * math.pi * hf.r * hf.r)
        v_chk = compute_vpt_direct_from_s1(hf, pairs, s_v, zero_range=False, mu=MU_PI_FM)
        s1_check_err = float(np.max(np.abs(v_chk["dir_1"] - vpt_fr["dir_1"])) / max(1e-12, np.max(np.abs(vpt_fr["dir_1"]))))

    def eval_ipm(vdict, key_pref):
        return [-2.0 * float(np.sum(f_S * vdict[f"{key_pref}_{T}"] / e_unp)) for T in (0, 1, 2)]

    def eval_rpa(vdict, key_pref, s_arr=S_lam):
        return [-2.0 * float(np.sum(s_arr[mask] * (vdict[f"{key_pref}_{T}"] @ Zp)[mask] / en[mask])) for T in (0, 1, 2)]

    ipm_zr_dir = eval_ipm(vpt_zr, "dir")
    ipm_fr_dir = eval_ipm(vpt_fr, "dir")
    ipm_fr_ex = eval_ipm(vpt_fr, "ex")
    ipm_fr_tot = eval_ipm(vpt_fr, "tot")

    A_zr_dir = eval_rpa(vpt_zr, "dir")
    A_fr_dir = eval_rpa(vpt_fr, "dir")
    A_fr_ex = eval_rpa(vpt_fr, "ex")
    A_fr_tot = eval_rpa(vpt_fr, "tot")
    A_S1 = eval_rpa(vpt_fr, "tot", S1_lam)
    A_S2 = eval_rpa(vpt_fr, "tot", S2_lam)

    # Diagram B (B1 + B2 + B3), including BOTH particle (u_i^2, a,+ -> i,+) and hole (+v_i^2, i,- -> a,-) channels
    cand, W11_dir = compute_core_weak_potential_me(hf, val, zero_range=False, include_exchange=False)
    b_dir_res = compute_diagram_B_vectors(hf, pairs, val, cand, W11_dir, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="both", de_min=de_min)
    b_dir_u2_res = compute_diagram_B_vectors(hf, pairs, val, cand, W11_dir, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="u2", de_min=de_min)
    b_dir_v2_res = compute_diagram_B_vectors(hf, pairs, val, cand, W11_dir, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="v2", de_min=de_min)
    B_dir = [b_dir_res[T]["B_tot"] for T in (0, 1, 2)]
    B_dir_u2 = [b_dir_u2_res[T]["B_tot"] for T in (0, 1, 2)]
    B_dir_v2 = [b_dir_v2_res[T]["B_tot"] for T in (0, 1, 2)]
    B_dir_12 = [b_dir_res[T]["B_12"] for T in (0, 1, 2)]
    B_dir_1 = [b_dir_res[T]["B1"] for T in (0, 1, 2)]
    B_dir_2 = [b_dir_res[T]["B2"] for T in (0, 1, 2)]
    B_dir_3 = [b_dir_res[T]["B3"] for T in (0, 1, 2)]

    if compute_ex_W11:
        _, W11_tot = compute_core_weak_potential_me(hf, val, zero_range=False, include_exchange=True)
        b_tot_res = compute_diagram_B_vectors(hf, pairs, val, cand, W11_tot, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="both", de_min=de_min)
        b_tot_u2_res = compute_diagram_B_vectors(hf, pairs, val, cand, W11_tot, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="u2", de_min=de_min)
        b_tot_v2_res = compute_diagram_B_vectors(hf, pairs, val, cand, W11_tot, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="v2", de_min=de_min)
        B_tot = [b_tot_res[T]["B_tot"] for T in (0, 1, 2)]
        B_tot_u2 = [b_tot_u2_res[T]["B_tot"] for T in (0, 1, 2)]
        B_tot_v2 = [b_tot_v2_res[T]["B_tot"] for T in (0, 1, 2)]
    else:
        W11_tot = W11_dir
        B_tot = B_dir
        B_tot_u2 = B_dir_u2
        B_tot_v2 = B_dir_v2

    Full_AB = [A_fr_tot[T] + B_tot[T] for T in (0, 1, 2)]

    # Type I/II/III decomposition (IPM finite-range total, matching Yanase & Shimizu 2020)
    type_decomp = None
    if do_type_decomp:
        td: Dict[str, List[float]] = {k: [0.0, 0.0, 0.0] for k in ("Type_I", "Type_II", "Type_III", "Other")}
        for idx, pr in enumerate(pairs):
            if pr.q != 0:
                continue
            cls = classify_proton_pair(hf.states[pr.i1], hf.states[pr.i2])
            for T in (0, 1, 2):
                td[cls][T] += -2.0 * float(f_S[idx] * vpt_fr[f"tot_{T}"][idx] / e_unp[idx])
        type_decomp = td

    # Excitation-energy cumulative sums (both IPM and RPA Diagram A!)
    energy_cum = None
    if do_energy_cum:
        cuts = [5, 10, 15, 20, 25, 30, 40, 50, 60, 80, 100, int(e2qp_cut)]
        cuts = sorted(set(c for c in cuts if c <= e2qp_cut + 1))
        ipm_cum = {}
        rpa_cum = {}
        Wp_lam = [vpt_fr[f"tot_{T}"] @ Zp for T in (0, 1, 2)]
        for ec in cuts:
            mi = e_unp <= ec
            mr = mask & (en <= ec)
            ipm_cum[str(ec)] = [-2.0 * float(np.sum(f_S[mi] * vpt_fr[f"tot_{T}"][mi] / e_unp[mi])) for T in (0, 1, 2)]
            rpa_cum[str(ec)] = [-2.0 * float(np.sum(S_lam[mr] * Wp_lam[T][mr] / en[mr])) for T in (0, 1, 2)]
        energy_cum = {"cuts_MeV": cuts, "IPM_fr_tot": ipm_cum, "DiagA_fr_tot": rpa_cum}

    # 1^+ Arima-Horie spin polarization + 0^- spin-dipole renormalization of W_11 (Diagram C)
    spin_results = None
    g0_nat, g0p_nat = skyrme_landau_g0(hf)
    if compute_spin_pol and val.l == 0 and val.j2 == 1:
        spin_results = []
        for g0, g0p in g0_scan:
            sp = compute_1p_spin_polarization(hf, val, use_bcs=use_bcs, g0_mig=g0, g0p_mig=g0p, e2qp_cut=min(80.0, e2qp_cut))
            # Direct V_PT driven by polarized isovector spin density s_1(r)!
            v_pol = compute_vpt_direct_from_s1(hf, pairs, sp["s_1_tot"], zero_range=False, mu=MU_PI_FM)
            A_pol_dir = eval_rpa(v_pol, "dir")
            # Combine polarized direct + unpolarized exchange (and also record uniform s1q-scaled exchange bound)
            A_pol_tot = [A_pol_dir[T] + A_fr_ex[T] for T in (0, 1, 2)]
            A_pol_tot_exsc = [A_pol_dir[T] + sp["s1_quench_int"] * A_fr_ex[T] for T in (0, 1, 2)]
            # Also 0^- spin-dipole RPA renormalization of W_11 -> Diagram B_ren!
            W11_ren = compute_0m_renormalized_W11(hf, val, cand, W11_tot, use_bcs=use_bcs, g0_mig=g0, g0p_mig=g0p, e2qp_cut=min(100.0, e2qp_cut))
            b_ren = compute_diagram_B_vectors(hf, pairs, val, cand, W11_ren, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="both", de_min=de_min)
            B_ren = [b_ren[T]["B_tot"] for T in (0, 1, 2)]
            b_ren_u2 = compute_diagram_B_vectors(hf, pairs, val, cand, W11_ren, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="u2", de_min=de_min)
            b_ren_v2 = compute_diagram_B_vectors(hf, pairs, val, cand, W11_ren, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="v2", de_min=de_min)
            B_ren_u2 = [b_ren_u2[T]["B_tot"] for T in (0, 1, 2)]
            B_ren_v2 = [b_ren_v2[T]["B_tot"] for T in (0, 1, 2)]
            # Note: in Diagram B, the valence neutron wave function is also shifted by 1^+ core polarization,
            # while W_11 itself is renormalized by 0^- core polarization!
            Full_AB_ren = [A_fr_tot[T] + B_ren[T] for T in (0, 1, 2)]
            Full_Apol_Bren = [A_pol_tot[T] + B_ren[T] for T in (0, 1, 2)]
            Full_Apol_exsc_Bren = [A_pol_tot_exsc[T] + B_ren[T] for T in (0, 1, 2)]
            spin_results.append({
                "g0": g0, "g0p": g0p,
                "mu_schmidt": sp["mu_schmidt"],
                "mu_tot": sp["mu_tot"],
                "dmu_core": sp["dmu_core"],
                "int_ds_p": sp["int_ds_p"],
                "int_ds_n": sp["int_ds_n"],
                "s1_quench_int": sp["s1_quench_int"],
                "A_pol_dir": A_pol_dir,
                "A_pol_tot": A_pol_tot,
                "A_pol_tot_exsc": A_pol_tot_exsc,
                "B_0m_ren": B_ren,
                "B_0m_ren_u2": B_ren_u2,
                "B_0m_ren_v2": B_ren_v2,
                "Full_A_Bren": Full_AB_ren,
                "Full_Apol_Bren": Full_Apol_Bren,
                "Full_Apol_exsc_Bren": Full_Apol_exsc_Bren,
            })

    # Collect valence occupations
    occ_p = {s.label: round(s.occ, 4) for s in hf.states if s.q == 0 and s.label in VALENCE_P_LABELS}
    occ_n = {s.label: round(s.occ, 4) for s in hf.states if s.q == 1 and s.label.replace("n:", "p:") in VALENCE_P_LABELS}

    # Also compute magnetic moment of pure HF/BCS valence neutron (1+ spin pol) if l > 0 (e.g. 199Hg)
    mu_info = None
    if compute_spin_pol and val.l > 0:
        sp = compute_1p_spin_polarization(hf, val, use_bcs=use_bcs, g0_mig=0.0, g0p_mig=0.65, e2qp_cut=min(80.0, e2qp_cut))
        W11_ren = compute_0m_renormalized_W11(hf, val, cand, W11_tot, use_bcs=use_bcs, g0_mig=0.0, g0p_mig=0.65, e2qp_cut=min(100.0, e2qp_cut))
        b_ren = compute_diagram_B_vectors(hf, pairs, val, cand, W11_ren, en, Zp, spur_cut=spur_cut, use_bcs=use_bcs, bcs_weight_mode="both", de_min=de_min)
        B_ren = [b_ren[T]["B_tot"] for T in (0, 1, 2)]
        mu_info = {
            "g0": 0.0, "g0p": 0.65,
            "mu_schmidt": sp["mu_schmidt"], "mu_tot": sp["mu_tot"],
            "s1_quench_int": sp["s1_quench_int"],
            "B_0m_ren": B_ren,
            "Full_A_Bren": [A_fr_tot[T] + B_ren[T] for T in (0, 1, 2)],
        }

    return {
        "Z": Z, "N": N, "force": force_name, "val_label": val_label,
        "val_eps": float(val.eps), "val_occ": float(val.occ),
        "R_box": R_box, "h": h, "l_max": l_max, "e2qp_cut": e2qp_cut,
        "Vp": Vp, "Vn": Vn, "pairing_type": pairing_type, "use_bcs": use_bcs,
        "converged": hf.converged, "n_iter": hf.n_iter,
        "E_tot": float(hf.E_tot), "rms_p": float(hf.rms_p), "rms_n": float(hf.rms_n), "rms_ch": float(hf.rms_ch),
        "gap_p": float(hf.gap_p), "gap_n": float(hf.gap_n),
        "n_pairs": len(pairs), "E_spur": float(en[i_sp]), "B_P_spur_frac": sp_frac,
        "skyrme_landau_g0": g0_nat, "skyrme_landau_g0p": g0p_nat,
        "s1_check_rel_err": s1_check_err,
        "occ_p_val": occ_p, "occ_n_val": occ_n,
        "IPM_zr_dir": ipm_zr_dir,
        "IPM_fr_dir": ipm_fr_dir,
        "IPM_fr_ex": ipm_fr_ex,
        "IPM_fr_tot": ipm_fr_tot,
        "DiagA_zr_dir": A_zr_dir,
        "DiagA_fr_dir": A_fr_dir,
        "DiagA_fr_ex": A_fr_ex,
        "DiagA_fr_tot": A_fr_tot,
        "DiagA_S1": A_S1,
        "DiagA_S2": A_S2,
        "DiagB_dir": B_dir,
        "DiagB_dir_u2": B_dir_u2,
        "DiagB_dir_v2": B_dir_v2,
        "DiagB_dir_12": B_dir_12,
        "DiagB_dir_B1": B_dir_1,
        "DiagB_dir_B2": B_dir_2,
        "DiagB_dir_B3": B_dir_3,
        "DiagB_tot": B_tot,
        "DiagB_tot_u2": B_tot_u2,
        "DiagB_tot_v2": B_tot_v2,
        "Full_AB": Full_AB,
        "type_decomp_IPM_fr": type_decomp,
        "energy_cum": energy_cum,
        "spin_pol_scan": spin_results,
        "hg_spin_check": mu_info,
    }


def fmt(v):
    return "(" + ", ".join(f"{x:+.4f}" for x in v) + ")"


def main() -> None:
    out_dir = Path("submission/PC-007179/data")
    out_dir.mkdir(parents=True, exist_ok=True)
    results: Dict[str, object] = {}

    def _load_or_run(fname: str, fn):
        p = out_dir / fname
        if p.exists() and os.environ.get("XE129_FORCE_RERUN", "0") != "1":
            print(f"[checkpoint] Loaded {p}")
            return json.loads(p.read_text())
        data = fn()
        with open(p, "w") as f:
            json.dump(data, f, indent=2)
        print(f"[checkpoint] Saved {p} ({p.stat().st_size} bytes)")
        return data

    t_start = time.time()
    print("=== 1. 129Xe MAIN 5-FORCE STUDY (128Xe + 2s1/2 n, mixed pairing V=340 MeV fm^3) ===")

    def stage1():
        main_129 = {}
        for name in ("SkM*", "SLy4", "SkP", "SIII", "SkO'"):
            p_f = out_dir / f"xe129_s1_{name.replace('*', 'star').replace(chr(39), 'p')}.json"
            if p_f.exists() and os.environ.get("XE129_FORCE_RERUN", "0") != "1":
                r = json.loads(p_f.read_text())
                print(f"[checkpoint] Loaded {p_f}")
            else:
                t0 = time.time()
                # SkP has m*/m ~ 1 and J^2 term; use gentler mixing (note: residual oscillation ~0.03 MeV)
                mix = 0.15 if name == "SkP" else 0.20
                mit = 450 if name == "SkP" else 600
                r = analyze_nucleus(
                    54, 74, name, "n:2s1/2",
                    R_box=20.0, h=0.2, l_max=8, e2qp_cut=100.0,
                    Vp=340.0, Vn=340.0, pairing_type="mixed", ecut_pair=5.0,
                    use_bcs=True, compute_ex_W11=True, compute_spin_pol=True,
                    max_iter=mit, mix=mix,
                    do_type_decomp=(name in ("SkM*", "SLy4", "SkO'")),
                    do_energy_cum=(name in ("SkM*", "SLy4", "SkO'")),
                )
                with open(p_f, "w") as f:
                    json.dump(r, f, indent=2)
                dt = time.time() - t0
                print(
                    f"{name:4s} ({dt:.1f}s) cv={r['converged']} E={r['E_tot']:.1f} r_ch={r['rms_ch']:.3f} "
                    f"gaps=({r['gap_p']:.2f},{r['gap_n']:.2f}) Esp={r['E_spur']:+.2f}({r['B_P_spur_frac']:.3f}) "
                    f"s1chk={r['s1_check_rel_err']:.2e}"
                )
            main_129[name] = r
            print(f"  IPM_zr_dir = {fmt(r['IPM_zr_dir'])} | IPM_fr_tot = {fmt(r['IPM_fr_tot'])}")
            print(f"  DiagA_dir  = {fmt(r['DiagA_fr_dir'])} | DiagA_ex = {fmt(r['DiagA_fr_ex'])} | DiagA_tot = {fmt(r['DiagA_fr_tot'])}")
            print(f"  DiagA S1   = {fmt(r['DiagA_S1'])} | S2 = {fmt(r['DiagA_S2'])}")
            print(f"  DiagB_dir  = {fmt(r['DiagB_dir'])} | DiagB_tot = {fmt(r['DiagB_tot'])}")
            print(f"  Full A+B   = {fmt(r['Full_AB'])}")
            if r["spin_pol_scan"]:
                for sp in r["spin_pol_scan"]:
                    print(
                        f"  [g0={sp['g0']:.2f},g0'={sp['g0p']:.2f}] mu={sp['mu_tot']:+.3f}(sch={sp['mu_schmidt']:+.3f}) "
                        f"s1q={sp['s1_quench_int']:.3f} | A_pol={fmt(sp['A_pol_tot'])} B_ren={fmt(sp['B_0m_ren'])} "
                        f"Full_A+Bren={fmt(sp['Full_A_Bren'])} Full_Apol+Bren={fmt(sp['Full_Apol_Bren'])}"
                    )
            if r["type_decomp_IPM_fr"]:
                td = r["type_decomp_IPM_fr"]
                print(f"  Type I={fmt(td['Type_I'])} II={fmt(td['Type_II'])} III={fmt(td['Type_III'])}")
        return main_129

    results["xe129_5force"] = _load_or_run("xe129_stage1_5force.json", stage1)

    print("\n=== 2. 129Xe CORE & PAIRING & OCCUPATION SENSITIVITY (SkM* & SLy4) ===")

    def stage2():
        sens = {}
        sm_occ = {
            "p:0s1/2": 1.0, "p:0p3/2": 1.0, "p:0p1/2": 1.0, "p:0d5/2": 1.0, "p:1s1/2": 1.0, "p:0d3/2": 1.0,
            "p:0f7/2": 1.0, "p:1p3/2": 1.0, "p:0f5/2": 1.0, "p:1p1/2": 1.0, "p:0g9/2": 1.0,
            "p:0g7/2": 0.5,
            "n:0s1/2": 1.0, "n:0p3/2": 1.0, "n:0p1/2": 1.0, "n:0d5/2": 1.0, "n:1s1/2": 1.0, "n:0d3/2": 1.0,
            "n:0f7/2": 1.0, "n:1p3/2": 1.0, "n:0f5/2": 1.0, "n:1p1/2": 1.0, "n:0g9/2": 1.0,
            "n:0g7/2": 1.0, "n:1d5/2": 1.0, "n:1d3/2": 1.0, "n:0h11/2": 0.5,
        }
        sens["SkM*_SM_occ_nopair"] = analyze_nucleus(
            54, 74, "SkM*", "n:2s1/2", use_bcs=False, custom_occ=sm_occ,
            compute_ex_W11=False, compute_spin_pol=True, g0_scan=((0.0, 0.65),), do_type_decomp=True,
        )
        print(f"  SkM* SM_occ: IPM_zr={fmt(sens['SkM*_SM_occ_nopair']['IPM_zr_dir'])} IPM_fr={fmt(sens['SkM*_SM_occ_nopair']['IPM_fr_tot'])} "
              f"A={fmt(sens['SkM*_SM_occ_nopair']['DiagA_fr_tot'])} Full={fmt(sens['SkM*_SM_occ_nopair']['Full_AB'])}")

        sens["SkM*_130Xe_core"] = analyze_nucleus(
            54, 76, "SkM*", "n:2s1/2", Vp=340.0, Vn=340.0, pairing_type="mixed",
            use_bcs=True, compute_ex_W11=False, compute_spin_pol=True, g0_scan=((0.0, 0.65),),
        )
        print(f"  SkM* 130Xe:  IPM_fr={fmt(sens['SkM*_130Xe_core']['IPM_fr_tot'])} "
              f"A={fmt(sens['SkM*_130Xe_core']['DiagA_fr_tot'])} Full={fmt(sens['SkM*_130Xe_core']['Full_AB'])}")

        for ptype, Vv in (("volume", 230.0), ("mixed", 260.0), ("mixed", 420.0), ("surface", 520.0)):
            key = f"SkM*_{ptype}_{int(Vv)}"
            rs = analyze_nucleus(
                54, 74, "SkM*", "n:2s1/2", Vp=Vv, Vn=Vv, pairing_type=ptype,
                use_bcs=True, compute_ex_W11=False, compute_spin_pol=False,
            )
            sens[key] = rs
            print(f"  {key:20s}: gaps=({rs['gap_p']:.2f},{rs['gap_n']:.2f}) A={fmt(rs['DiagA_fr_tot'])} B={fmt(rs['DiagB_dir'])} Full={fmt(rs['Full_AB'])}")

        # Blocking sensitivity: exclude valence 2s1/2 from core 1^- pairs (prevents any double counting with Diagram B)
        for key, n_nuc, bn, bnl in (
            ("SkM*_N74_blkA", 74, None, "n:2s1/2"),
            ("SkM*_N75_blkHF_blkA", 75, "n:2s1/2", "n:2s1/2"),
        ):
            rs = analyze_nucleus(
                54, n_nuc, "SkM*", "n:2s1/2", Vp=340.0, Vn=340.0, pairing_type="mixed",
                use_bcs=True, blocked_n=bn, blocked_n_label=bnl,
                compute_ex_W11=False, compute_spin_pol=True, g0_scan=((0.0, 0.65),),
            )
            sens[key] = rs
            print(f"  {key:20s}: gaps=({rs['gap_p']:.2f},{rs['gap_n']:.2f}) A={fmt(rs['DiagA_fr_tot'])} B={fmt(rs['DiagB_dir'])} Full={fmt(rs['Full_AB'])}")

        # Diagram-B |de_sp| cutoff sensitivity (SkM*, direct Diag B)
        for dm in (0.1, 1.0, 2.0):
            key = f"SkM*_demin_{str(dm).replace('.', 'p')}"
            rs = analyze_nucleus(
                54, 74, "SkM*", "n:2s1/2", Vp=340.0, Vn=340.0, pairing_type="mixed",
                use_bcs=True, de_min=dm, compute_ex_W11=False, compute_spin_pol=False,
            )
            sens[key] = rs
            print(f"  {key:20s}: B={fmt(rs['DiagB_dir'])} Full={fmt(rs['Full_AB'])}")
        return sens

    results["xe129_sensitivity"] = _load_or_run("xe129_stage2_sens.json", stage2)

    print("\n=== 3. CONVERGENCE STUDY (SkM*, 128Xe + 2s1/2 n) ===")
    conv_keys = (
        "R_box", "h", "l_max", "e2qp_cut", "converged", "E_tot", "rms_ch",
        "gap_p", "gap_n", "val_eps", "n_pairs", "E_spur", "B_P_spur_frac",
        "IPM_fr_tot", "DiagA_fr_dir", "DiagA_fr_ex", "DiagA_fr_tot", "DiagB_dir", "Full_AB",
    )

    def stage3():
        conv: Dict[str, List[Dict[str, object]]] = {"R_box": [], "h": [], "l_max": [], "e2qp_cut": []}
        for Rb in (16.0, 20.0, 24.0, 28.0):
            rc = analyze_nucleus(
                54, 74, "SkM*", "n:2s1/2", R_box=Rb, h=0.2, l_max=8, e2qp_cut=100.0,
                compute_ex_W11=False, compute_spin_pol=False,
            )
            conv["R_box"].append({k: rc[k] for k in conv_keys})
            print(f"  R_box={Rb:4.1f}: E={rc['E_tot']:.2f} Esp={rc['E_spur']:+.2f} N={rc['n_pairs']:4d} A={fmt(rc['DiagA_fr_tot'])} Full={fmt(rc['Full_AB'])}")
        for hh in (0.25, 0.20, 0.15, 0.125):
            rc = analyze_nucleus(
                54, 74, "SkM*", "n:2s1/2", R_box=20.0, h=hh, l_max=8, e2qp_cut=100.0,
                compute_ex_W11=False, compute_spin_pol=False,
            )
            conv["h"].append({k: rc[k] for k in conv_keys})
            print(f"  h={hh:5.3f}:   E={rc['E_tot']:.2f} Esp={rc['E_spur']:+.2f} N={rc['n_pairs']:4d} A={fmt(rc['DiagA_fr_tot'])} Full={fmt(rc['Full_AB'])}")
        for lm in (6, 7, 8, 9, 10):
            rc = analyze_nucleus(
                54, 74, "SkM*", "n:2s1/2", R_box=20.0, h=0.2, l_max=lm, e2qp_cut=100.0,
                compute_ex_W11=False, compute_spin_pol=False,
            )
            conv["l_max"].append({k: rc[k] for k in conv_keys})
            print(f"  l_max={lm:2d}:  E={rc['E_tot']:.2f} Esp={rc['E_spur']:+.2f} N={rc['n_pairs']:4d} A={fmt(rc['DiagA_fr_tot'])} Full={fmt(rc['Full_AB'])}")
        for ec in (60.0, 80.0, 100.0, 120.0, 150.0):
            rc = analyze_nucleus(
                54, 74, "SkM*", "n:2s1/2", R_box=20.0, h=0.2, l_max=8, e2qp_cut=ec, e_sp_max=max(160.0, ec + 40.0),
                compute_ex_W11=False, compute_spin_pol=False,
            )
            conv["e2qp_cut"].append({k: rc[k] for k in conv_keys})
            print(f"  ecut={ec:5.1f}: E={rc['E_tot']:.2f} Esp={rc['E_spur']:+.2f} N={rc['n_pairs']:4d} A={fmt(rc['DiagA_fr_tot'])} Full={fmt(rc['Full_AB'])}")
        return conv

    results["convergence_SkM*"] = _load_or_run("xe129_stage3_conv.json", stage3)

    print("\n=== 4. 199Hg SPHERICAL CONTROL (SkM*, SLy4, SkO') vs Ban (2010) & de Jesus-Engel (2005) ===")

    def stage4():
        hg = {}
        for name in ("SkM*", "SLy4", "SkO'"):
            rh = analyze_nucleus(
                80, 118, name, "n:2p1/2", R_box=20.0, h=0.2, l_max=8, e2qp_cut=100.0,
                Vp=350.0, Vn=350.0, pairing_type="mixed", use_bcs=True,
                compute_ex_W11=True, compute_spin_pol=True,
            )
            hg[name] = rh
            print(f"  199Hg {name:4s}: A={fmt(rh['DiagA_fr_tot'])} B={fmt(rh['DiagB_tot'])} Full={fmt(rh['Full_AB'])} "
                  f"mu={rh['hg_spin_check']['mu_tot']:+.3f}(sch={rh['hg_spin_check']['mu_schmidt']:+.3f}) "
                  f"Full_Bren={fmt(rh['hg_spin_check']['Full_A_Bren'])}")
        return hg

    results["hg199_control"] = _load_or_run("xe129_stage4_hg199.json", stage4)

    out_path = out_dir / "xe129_results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} ({out_path.stat().st_size} bytes) in {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
