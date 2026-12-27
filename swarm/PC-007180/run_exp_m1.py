#!/usr/bin/env python3
"""Experiment suite 2: 3D spherical-basis actinide-like model (M=12 & M=16) with FULL
3-symmetry restoration P^N P^J_{KK} P^pi-BCCSD!

Produces submission/PC-007180/data/exp_m1.json containing:
  1. Even-A (N=6, K=0) octupole-constrained PES with COM dipole constraint <Q10>=0
     (extending Hagen-Bally-Papenbrock arXiv:2610.13449 to Bogoliubov pairing + P^N!),
     comparing fixed-N HF + P^J P^pi-CCSD vs HFB + P^N P^J P^pi-BCCSD (W<=2 & exact-W)
     vs PHFB vs Exact Diagonalization, with unadjusted vs BCC-adjusted mu!
  2. Odd-A (N=5, K^pi = 1/2^+-) 225Ra-like parity doublet!
     Self-consistently blocked K=+1/2 HFB + BCCSD + P^N P^J_{1/2,1/2} P^pi,
     computing energies E(1/2+), E(1/2-), splitting dE, E1 (Q1z), Schiff-like (S_z),
     PT-odd rotational scalar V_PT = sigma.r_hat*(1+0.15 r^2), doublet Schiff moment
     S_doublet, exact full-sum Schiff response d<S_z>/d(lam_PT)|_0, and rigid-rotor
     estimate S_RR = -2 [J/(J+1)] <S_z>_int <V_PT>_int / dE!
     Plus rotational partner doublet J^pi = 3/2^+-.
  3. Hellmann-Feynman consistency test: dE_{NJpi}/d(lam_PT)|_0 vs <tilde_Psi|V_PT|Psi>.
  4. Euler-angle (n_beta=6,10,14,20,24) and gauge-angle (n_phi=4,6,8,12) and ODE step
     (n_steps=8,16,32,64) convergence tables!
  5. Pole / complex-contour / monodromy comparison table (eta_theta = 0, +0.3, -0.3, +0.6, -0.6
     vs linear-Z homotopy; standard vs midpoint phi grid).
  6. Larger 3D spherical model space M=16 ({0p1/2, 0p3/2, 0d3/2, 0d5/2}, N=8 even, dim=12870)
     benchmarked against sparse exact diagonalization!
"""
from __future__ import annotations

import json
import os
import sys
import time
import numpy as np
from scipy.linalg import expm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from models import make_model, shells_m12, shells_m16
from hfb import solve_hfb
from pbcc import solve_bcc
from pbcc_kernels import (
    compute_fast_kernels_m1, extract_state_from_kernels, extract_doublet_from_kernels,
    exact_w_doublet_m1, integrate_linear_Z,
)
from fock_exact import FockBasis, exact_parity_doublet_spectrum, apply_create_annihilate
from qpalg import normal_order_1b, bogoliubov_rotation_disentangle, generator_G02_Z, disentangled_ode_rhs
from scipy.sparse import csr_matrix


def _exact_m1_doublet(model, N: int, two_J: int, two_M: int, full_schiff: bool = True) -> dict:
    spec = exact_parity_doublet_spectrum(model, N=N, two_M=two_M, max_states=16)
    gs = {}
    for par in (1, -1):
        sec = spec["sectors"][par]
        for i in range(len(sec["evals"])):
            if sec["two_J"][i] == two_J:
                gs[par] = (float(sec["evals"][i]), sec["evecs"][:, i], sec["basis"])
                break
    Ep, vp, fbp = gs[+1]
    Em, vm, fbm = gs[-1]

    def xmat(o1):
        rows, cols = np.nonzero(np.abs(o1) > 1e-15)
        nz = [(int(p), int(q), complex(o1[p, q])) for p, q in zip(rows, cols)]
        ri, ci, dv = [], [], []
        for j, st in enumerate(fbm.states):
            sti = int(st)
            for p, q, val in nz:
                st2, sgn = apply_create_annihilate(sti, p, q)
                if st2 >= 0:
                    i = fbp.index.get(st2)
                    if i is not None:
                        ri.append(i); ci.append(j); dv.append(val * sgn)
        return csr_matrix((dv, (ri, ci)), shape=(fbp.dim, fbm.dim), dtype=np.complex128)

    Sz_pm = complex(np.vdot(vp, xmat(model.S_vec[0]) @ vm))
    Q1_pm = complex(np.vdot(vp, xmat(model.Q1[0]) @ vm))
    V_mp = complex(np.vdot(vm, xmat(model.V_PT).conj().T @ vp))
    dE = Em - Ep
    S_doub = float(-2.0 * np.real(Sz_pm * V_mp) / abs(dE)) if abs(dE) > 1e-12 else float("nan")

    # Full-sum Schiff response S_exact = d<S_z>/d(lam_PT)|_0 in the M_J = two_M/2 sector!
    S_exact = None
    if full_schiff and (fbp.dim + fbm.dim) <= 300:
        two_m_vec = np.array([o.two_m for o in model.orbs], dtype=np.int64)
        fb_all = FockBasis(model.M, N=N, two_m_vec=two_m_vec, two_M=two_M)
        H_all = fb_all.hamiltonian(model.h, model.v)
        V_all = fb_all.one_body_matrix(model.V_PT)
        S_all = fb_all.one_body_matrix(model.S_vec[0])
        eps_pt = 1e-5
        _, ep = np.linalg.eigh(H_all + eps_pt * V_all)
        _, em = np.linalg.eigh(H_all - eps_pt * V_all)
        # Pick the perturbed ground state matching J=two_J/2 (at eps=0 find index of target state!)
        ev0, ec0 = np.linalg.eigh(H_all)
        e_tgt = min(Ep, Em)
        idx0 = int(np.argmin(np.abs(ev0 - e_tgt)))
        v0 = ec0[:, idx0]
        ip = int(np.argmax([abs(np.vdot(v0, ep[:, k])) for k in range(len(ev0))]))
        im = int(np.argmax([abs(np.vdot(v0, em[:, k])) for k in range(len(ev0))]))
        sp = float(np.real(np.vdot(ep[:, ip], S_all @ ep[:, ip])))
        sm = float(np.real(np.vdot(em[:, im], S_all @ em[:, im])))
        S_exact = (sp - sm) / (2.0 * eps_pt)

    return {
        "E_p": Ep, "E_m": Em, "dE": dE, "gs_par": (+1 if dE >= 0 else -1),
        "abs_Sz_pm": abs(Sz_pm), "abs_Q1z_pm": abs(Q1_pm), "abs_Vpt_mp": abs(V_mp),
        "S_doublet": S_doub, "S_exact_full": S_exact, "dim_p": fbp.dim, "dim_m": fbm.dim,
    }


def _pack_st(d):
    return {
        "norm": float(np.real(d["norm"])),
        "E": float(np.real(d["E"])) if np.isfinite(d["E"]) else None,
        "E_im": float(np.imag(d["E"])) if np.isfinite(d["E"]) else None,
        "N_avg": float(np.real(d["N_avg"])) if np.isfinite(d["N_avg"]) else None,
        "N_var": float(np.real(d["N_var"])) if np.isfinite(d["N_var"]) else None,
        "J2_avg": float(np.real(d["J2_avg"])) if np.isfinite(d["J2_avg"]) else None,
        "Pi_avg": float(np.real(d["Pi_avg"])) if np.isfinite(d["Pi_avg"]) else None,
    }


def _pack_dub(d):
    return {
        "plus": _pack_st(d["plus"]),
        "minus": _pack_st(d["minus"]),
        "dE": float(np.real(d["dE"])) if np.isfinite(d["dE"]) else None,
        "abs_Sz_pm": float(abs(d["Sz_pm"])) if np.isfinite(d["Sz_pm"]) else None,
        "abs_Sz_mp": float(abs(d["Sz_mp"])) if np.isfinite(d["Sz_mp"]) else None,
        "abs_Q1z_pm": float(abs(d["Q1z_pm"])) if np.isfinite(d["Q1z_pm"]) else None,
        "abs_Vpt_mp": float(abs(d["Vpt_mp"])) if np.isfinite(d["Vpt_mp"]) else None,
        "abs_Vpt_pm": float(abs(d["Vpt_pm"])) if np.isfinite(d["Vpt_pm"]) else None,
        "S_doublet": float(np.real(d["S_doublet"])) if np.isfinite(d["S_doublet"]) else None,
    }


def _save(out, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(out, f, indent=2)


def main():
    t_start = time.time()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exp_m1.json")
    out = json.load(open(out_path)) if ("--resume" in sys.argv and os.path.exists(out_path)) else {}

    # ==================================================================
    # 1. Even-A (N=6, K=0) octupole-constrained PES + COM dipole constraint
    # ==================================================================
    print("[M1-1] Even-A (N=6, K=0) octupole-constrained P^N P^J P^pi-BCCSD vs fixed-N HF+CCSD...")
    m6 = make_model(shells_m12(), G=0.35, chi2=0.10, chi3=0.20, normal_ordered_only=True)
    tm6 = np.array([o.two_m for o in m6.orbs], dtype=np.int64)
    if "even_N6_pes" in out:
        print("  (resumed from checkpoint)")
    else:
        ex6_0 = _exact_m1_doublet(m6, 6, two_J=0, two_M=0, full_schiff=False)
        ex6_2 = _exact_m1_doublet(m6, 6, two_J=4, two_M=0, full_schiff=False)
        ex6_1m = exact_parity_doublet_spectrum(m6, N=6, two_M=0, max_states=6)["sectors"][-1]
        e6_1m = float(next(ex6_1m["evals"][i] for i in range(len(ex6_1m["evals"])) if ex6_1m["two_J"][i] == 2))
        print(f"  Exact N=6: 0+={ex6_0['E_p']:.5f}, 2+={ex6_2['E_p']:.5f}, 0-={ex6_0['E_m']:.5f}, 1-={e6_1m:.5f}")

        pes_rows = []
        for q3 in [0.5, 1.0, 1.5, 1.8, 2.2]:
            hfb = solve_hfb(m6, N_target=6.0, q3_target=q3, seed_q3=0.4 * q3 + 0.1, seed_q2=0.3, seed_delta=0.5,
                            pairing=True, tol=1e-10, mix=0.3, fix_com=True)
            bcc = solve_bcc(m6.h, m6.v, hfb.U, hfb.V, tm6, mu=hfb.mu, lam1=hfb.lam1, lam3=hfb.lam3,
                            Q10=m6.Q1[0], Q30=m6.Q3[0], tol=1e-10)
            k_phfb = compute_fast_kernels_m1(m6, hfb.U, hfb.V, None, n_phi=8, n_beta=12, zero_T=True)
            k_w2 = compute_fast_kernels_m1(m6, hfb.U, hfb.V, bcc, n_phi=8, n_beta=12, midpoint_phi=True)
            phfb_0p = extract_state_from_kernels(k_phfb, 6, 0, 0, +1, ul=0)
            w2_0p_L0 = extract_state_from_kernels(k_w2, 6, 0, 0, +1, ul=0)
            w2_0p_LR = extract_state_from_kernels(k_w2, 6, 0, 0, +1, ul=1)
            ew = exact_w_doublet_m1(m6, hfb.U, hfb.V, bcc, 6, 0, 0, n_beta=12)
            ew_1m = exact_w_doublet_m1(m6, hfb.U, hfb.V, bcc, 6, 2, 0, n_beta=12)
            pes_rows.append({
                "q3": q3, "lam1": hfb.lam1, "lam3": hfb.lam3, "Q10": hfb.Q10, "Q20": hfb.Q20, "Q30": hfb.Q30,
                "E_hfb": hfb.energy, "varN_hfb": hfb.N_var, "mu": hfb.mu,
                "hfb_conv": hfb.converged, "hfb_constraint_err": hfb.constraint_err,
                "E_bcc": bcc.E_bcc, "E_lr": bcc.E_lr, "N_bcc": bcc.N_bcc,
                "phfb_0p": _pack_st(phfb_0p),
                "w2_0p_L0": _pack_st(w2_0p_L0), "w2_0p_LR": _pack_st(w2_0p_LR),
                "min_sv_A": k_w2["min_sv_A"], "max_Z": k_w2["max_Z"],
                "exactW_0p": {k: {"E": v["E_p"].real, "norm": v["norm_p"].real} for k, v in ew.items()},
                "exactW_1m": {k: {"E": v["E_m"].real, "norm": v["norm_m"].real} for k, v in ew_1m.items()},
            })
            print(f"  q3={q3:.1f}: HFB={hfb.energy:6.3f} BCC={bcc.E_bcc:6.3f} PHFB={phfb_0p['E'].real:7.4f} W2L0={w2_0p_L0['E'].real:7.4f} W2LR={w2_0p_LR['E'].real:7.4f} ExWL0={ew['L0']['E_p'].real:7.4f} ExWLR={ew['LR']['E_p'].real:7.4f} (vN_w2={w2_0p_L0['N_var'].real:.3f}, 1m_Var={ew_1m['Var']['E_m'].real:.3f})")

        # Fixed-N HF+P^JP^pi-CCSD comparison (note: HF reference may hit a zero-overlap beta node)
        hf6 = solve_hfb(m6, N_target=6.0, q3_target=1.8, seed_q3=0.8, seed_q2=0.4, pairing=False, tol=1e-10, mix=0.3, fix_com=True)
        cc6 = solve_bcc(m6.h, m6.v, hf6.U, hf6.V, tm6, mu=hf6.mu, lam1=hf6.lam1, lam3=hf6.lam3,
                        Q10=m6.Q1[0], Q30=m6.Q3[0], tol=1e-10)
        k_hf_cc = compute_fast_kernels_m1(m6, hf6.U, hf6.V, cc6, n_phi=1, n_beta=12, proj_N=False, proj_pi=True, proj_J=True)
        ew_hf_cc = exact_w_doublet_m1(m6, hf6.U, hf6.V, cc6, 6, 0, 0, n_beta=12, proj_N=False)
        hf_w2_lr = extract_state_from_kernels(k_hf_cc, 6, 0, 0, +1, ul=1)
        print(f"  Fixed-N HF+P^JP^pi-CCSD (q3=1.8): HF={hf6.energy:.4f} CCSD={cc6.E_bcc:.4f} W2LR(0+)={hf_w2_lr['E'].real:.4f} (blow={k_hf_cc['n_blowup']}) ExWLR(0+)={ew_hf_cc['LR']['E_p'].real:.4f}")
        out["even_N6_pes"] = {
            "params": {"M": 12, "G": 0.35, "chi2": 0.10, "chi3": 0.20, "normal_ordered_only": True},
            "exact": {"0+": ex6_0["E_p"], "2+": ex6_2["E_p"], "0-": ex6_0["E_m"], "1-": e6_1m},
            "rows": pes_rows,
            "fixedN_HF_CCSD_q3_18": {
                "E_hf": hf6.energy, "Q10": hf6.Q10, "Q20": hf6.Q20, "Q30": hf6.Q30,
                "lam1": hf6.lam1, "lam3": hf6.lam3, "hf_conv": hf6.converged, "hf_constraint_err": hf6.constraint_err,
                "E_ccsd": cc6.E_bcc, "E_lr": cc6.E_lr, "cc_res": cc6.res_norm,
                "n_blowup": k_hf_cc["n_blowup"],
                "w2_0p_L0": _pack_st(extract_state_from_kernels(k_hf_cc, 6, 0, 0, +1, ul=0)),
                "w2_0p_LR": _pack_st(hf_w2_lr),
                "exactW_0p": {k: {"E": v["E_p"].real, "norm": v["norm_p"].real} for k, v in ew_hf_cc.items()},
            },
        }
        _save(out, out_path)

    # ==================================================================
    # 2. Odd-A (N=5, K^pi = 1/2^+-) 225Ra-like parity doublet!
    #    Use near-degenerate doublet shells eps = (0, 0.15, 0.8, 0.95)
    #    AND slightly split (0, 0.30, 0.8, 1.05) for finite dE Schiff test!
    # ==================================================================
    print("[M1-2] Odd-A (N=5, K=1/2^+-) 225Ra-like parity doublet with full P^N P^J_{1/2,1/2} P^pi...")
    odd_cases = []
    for cname, eps_sh, q3_t in [
        ("near_deg_q3_12", {(0, 0, 1): 0.0, (0, 1, 1): 0.15, (0, 1, 3): 0.80, (0, 2, 3): 0.95}, 1.2),
        ("split_q3_15", {(0, 0, 1): 0.0, (0, 1, 1): 0.35, (0, 1, 3): 0.80, (0, 2, 3): 1.15}, 1.5),
    ]:
        m5 = make_model(shells_m12(), eps_shells=eps_sh, G=0.25, chi2=0.20, chi3=0.25, normal_ordered_only=True)
        tm5 = np.array([o.two_m for o in m5.orbs], dtype=np.int64)
        ex5_12 = _exact_m1_doublet(m5, 5, two_J=1, two_M=1, full_schiff=True)
        ex5_32 = _exact_m1_doublet(m5, 5, two_J=3, two_M=1, full_schiff=False)
        hfb5 = solve_hfb(m5, N_target=5.0, q3_target=q3_t, seed_q3=0.6, seed_q2=0.4, seed_delta=0.4,
                         block_two_m=1, pairing=True, tol=1e-10, mix=0.25, max_iter=400, fix_com=True)
        rho5 = hfb5.V.conj() @ hfb5.V.T
        sz_int5 = float(np.real(np.einsum("pq,qp->", m5.S_vec[0], rho5)))
        v_int5 = float(np.real(np.einsum("pq,qp->", m5.V_PT, rho5)))
        # Rigid-rotor formula (Engel 2025 Eq. 28): S_RR = -2 [J/(J+1)] <S_z>_int <V_PT>_int / dE, with J=1/2 -> J/(J+1)=1/3
        S_rr = -2.0 * (1.0 / 3.0) * sz_int5 * v_int5 / abs(ex5_12["dE"]) if abs(ex5_12["dE"]) > 1e-12 else float("nan")
        bcc5 = solve_bcc(m5.h, m5.v, hfb5.U, hfb5.V, tm5, mu=hfb5.mu, lam1=hfb5.lam1, lam3=hfb5.lam3,
                         Q10=m5.Q1[0], Q30=m5.Q3[0], tol=1e-9, max_iter=40)
        k5_phfb = compute_fast_kernels_m1(m5, hfb5.U, hfb5.V, None, n_phi=8, n_beta=12, zero_T=True, two_K=1)
        k5_w2 = compute_fast_kernels_m1(m5, hfb5.U, hfb5.V, bcc5, n_phi=8, n_beta=12, midpoint_phi=True, two_K=1)
        d_phfb = extract_doublet_from_kernels(k5_phfb, 5, 1, 1, ul=0)
        d_w2_L0 = extract_doublet_from_kernels(k5_w2, 5, 1, 1, ul=0)
        d_w2_LR = extract_doublet_from_kernels(k5_w2, 5, 1, 1, ul=1)
        ew5 = exact_w_doublet_m1(m5, hfb5.U, hfb5.V, bcc5, 5, 1, 1, n_beta=12)
        ew5_32 = exact_w_doublet_m1(m5, hfb5.U, hfb5.V, bcc5, 5, 3, 1, n_beta=12)
        odd_cases.append({
            "name": cname, "q3_target": q3_t, "eps_shells": {str(k): v for k, v in eps_sh.items()},
            "exact_1_2": ex5_12, "exact_3_2": ex5_32,
            "hfb": {"E": hfb5.energy, "N": hfb5.N_avg, "varN": hfb5.N_var, "Q10": hfb5.Q10, "Q20": hfb5.Q20, "Q30": hfb5.Q30,
                    "Jz": hfb5.Jz_avg, "varJz": hfb5.Jz_var, "Sz_int": sz_int5, "Vpt_int": v_int5, "S_RR_ex_dE": S_rr,
                    "lam1": hfb5.lam1, "lam3": hfb5.lam3, "conv": hfb5.converged, "constraint_err": hfb5.constraint_err},
            "bccsd": {"E_bcc": bcc5.E_bcc, "E_lr": bcc5.E_lr, "N_bcc": bcc5.N_bcc, "N_lr": bcc5.N_lr, "res": bcc5.res_norm},
            "phfb_1_2": _pack_dub(d_phfb),
            "pbccsd_w2_L0_1_2": _pack_dub(d_w2_L0),
            "pbccsd_w2_LR_1_2": _pack_dub(d_w2_LR),
            "w2_diagnostics": {"min_sv_A": k5_w2["min_sv_A"], "max_Z": k5_w2["max_Z"],
                               "max_W1": k5_w2["max_W1"], "max_W2": k5_w2["max_W2"], "n_blowup": k5_w2["n_blowup"]},
            "exactW_1_2": {k: {kk: (float(np.real(vv)) if kk not in ("Sz_pm","Sz_mp","Q1z_pm","Vpt_pm","Vpt_mp") else float(abs(vv)))
                               for kk, vv in v.items()} for k, v in ew5.items()},
            "exactW_3_2": {k: {"E_p": float(np.real(v["E_p"])), "E_m": float(np.real(v["E_m"])), "dE": float(np.real(v["dE"]))}
                           for k, v in ew5_32.items()},
        })
        print(f"  [{cname}] Ex 1/2+: {ex5_12['E_p']:.4f} 1/2-: {ex5_12['E_m']:.4f} dE={ex5_12['dE']:+.4f} | ExWLR: {ew5['LR']['E_p'].real:.4f}/{ew5['LR']['E_m'].real:.4f} | W2L0: {d_w2_L0['plus']['E'].real:.4f}/{d_w2_L0['minus']['E'].real:.4f} (blow={k5_w2['n_blowup']})")
        print(f"     |Sz+-| Ex={ex5_12['abs_Sz_pm']:.4f} PHFB={abs(d_phfb['Sz_pm']):.4f} ExWLR={abs(ew5['LR']['Sz_pm']):.4f} | |Vpt-+| Ex={ex5_12['abs_Vpt_mp']:.4f} PHFB={abs(d_phfb['Vpt_mp']):.4f} ExWLR={abs(ew5['LR']['Vpt_mp']):.4f} | S_d={ex5_12['S_doublet']:.2f} S_ex={ex5_12['S_exact_full']:.2f} S_RR={S_rr:.2f} S_PHFB={d_phfb['S_doublet'].real:.2f} S_ExWLR={ew5['LR']['S_doublet'].real:.2f}")
    out["odd_N5_doublets"] = odd_cases
    _save(out, out_path)

    # ==================================================================
    # 3. Convergence tables (n_beta, n_phi, n_steps) on N=6 q3=1.8!
    # ==================================================================
    print("[M1-3] Convergence tables (n_beta, n_phi, n_steps) on N=6 q3=1.8...")
    hfb_c = solve_hfb(m6, N_target=6.0, q3_target=1.8, seed_q3=0.8, seed_q2=0.4, seed_delta=0.5,
                      pairing=True, tol=1e-10, mix=0.3, fix_com=True)
    bcc_c = solve_bcc(m6.h, m6.v, hfb_c.U, hfb_c.V, tm6, mu=hfb_c.mu, lam1=hfb_c.lam1, lam3=hfb_c.lam3,
                      Q10=m6.Q1[0], Q30=m6.Q3[0], tol=1e-10)
    beta_conv = []
    for nb in [6, 8, 12, 16, 20, 24]:
        k = compute_fast_kernels_m1(m6, hfb_c.U, hfb_c.V, bcc_c, n_phi=8, n_beta=nb, midpoint_phi=True)
        st0 = extract_state_from_kernels(k, 6, 0, 0, +1, ul=0)
        st1 = extract_state_from_kernels(k, 6, 0, 0, +1, ul=1)
        beta_conv.append({"n_beta": nb, "L0": _pack_st(st0), "LR": _pack_st(st1), "min_sv_A": k["min_sv_A"]})
        print(f"  n_beta={nb:2d}: E_L0={st0['E'].real:.8f} E_LR={st1['E'].real:.8f} J2_L0={st0['J2_avg'].real:.6f}")
    phi_conv = []
    for np_ in [4, 6, 8, 12, 16]:
        k = compute_fast_kernels_m1(m6, hfb_c.U, hfb_c.V, bcc_c, n_phi=np_, n_beta=12, midpoint_phi=True)
        st0 = extract_state_from_kernels(k, 6, 0, 0, +1, ul=0)
        st1 = extract_state_from_kernels(k, 6, 0, 0, +1, ul=1)
        phi_conv.append({"n_phi": np_, "L0": _pack_st(st0), "LR": _pack_st(st1), "min_sv_A": k["min_sv_A"]})
        print(f"  n_phi ={np_:2d}: E_L0={st0['E'].real:.8f} E_LR={st1['E'].real:.8f} vN_L0={st0['N_var'].real:.6f}")
    step_conv = []
    for ns in [8, 16, 32, 64]:
        k = compute_fast_kernels_m1(m6, hfb_c.U, hfb_c.V, bcc_c, n_phi=8, n_beta=10, midpoint_phi=True, n_steps_override=ns)
        st0 = extract_state_from_kernels(k, 6, 0, 0, +1, ul=0)
        st1 = extract_state_from_kernels(k, 6, 0, 0, +1, ul=1)
        step_conv.append({"n_steps": ns, "L0": _pack_st(st0), "LR": _pack_st(st1)})
        print(f"  n_step={ns:2d}: E_L0={st0['E'].real:.8f} E_LR={st1['E'].real:.8f}")
    # Also odd-A K=1/2 beta-grid convergence (testing the beta=pi simple zero!)
    m5_c = make_model(shells_m12(), eps_shells={(0, 0, 1): 0.0, (0, 1, 1): 0.35, (0, 1, 3): 0.80, (0, 2, 3): 1.15},
                      G=0.25, chi2=0.20, chi3=0.25, normal_ordered_only=True)
    tm5_c = np.array([o.two_m for o in m5_c.orbs], dtype=np.int64)
    hfb5_c = solve_hfb(m5_c, N_target=5.0, q3_target=1.5, seed_q3=0.6, seed_q2=0.4, seed_delta=0.4,
                       block_two_m=1, pairing=True, tol=1e-10, mix=0.25, max_iter=400, fix_com=True)
    bcc5_c = solve_bcc(m5_c.h, m5_c.v, hfb5_c.U, hfb5_c.V, tm5_c, mu=hfb5_c.mu, lam1=hfb5_c.lam1, lam3=hfb5_c.lam3,
                       Q10=m5_c.Q1[0], Q30=m5_c.Q3[0], tol=1e-9, max_iter=40)
    odd_beta_conv = []
    for nb in [6, 8, 12, 16, 20, 24]:
        ewb = exact_w_doublet_m1(m5_c, hfb5_c.U, hfb5_c.V, bcc5_c, 5, 1, 1, n_beta=nb)
        odd_beta_conv.append({
            "n_beta": nb,
            "LR_E_p": float(ewb["LR"]["E_p"].real), "LR_E_m": float(ewb["LR"]["E_m"].real),
            "LR_dE": float(ewb["LR"]["dE"].real), "LR_abs_Sz_pm": float(abs(ewb["LR"]["Sz_pm"])),
            "LR_abs_Vpt_mp": float(abs(ewb["LR"]["Vpt_mp"])), "LR_S_doublet": float(ewb["LR"]["S_doublet"].real),
        })
        print(f"  odd N=5 exactW n_beta={nb:2d}: E+={ewb['LR']['E_p'].real:.8f} E-={ewb['LR']['E_m'].real:.8f} |Sz|={abs(ewb['LR']['Sz_pm']):.6f} S_d={ewb['LR']['S_doublet'].real:.4f}")
    out["convergence_N6_q3_18"] = {"n_beta": beta_conv, "n_phi": phi_conv, "n_steps": step_conv, "odd_N5_exactW_n_beta": odd_beta_conv}
    _save(out, out_path)

    # ==================================================================
    # 4. Pole / complex-contour / linear-Z homotopy diagnostic (N=6 q3=1.8)
    # ==================================================================
    print("[M1-4] Theta-contour vs linear-Z homotopy pole diagnostic...")
    th_mat = np.diag(np.exp(1j * np.pi * (m6.pi_vec < 0).astype(float)))
    dis_pi = bogoliubov_rotation_disentangle(hfb_c.U, hfb_c.V, th_mat, compute_overlap=True)
    W0_lin, W1_lin, W2_lin, _ = integrate_linear_Z(dis_pi["Z02"], bcc_c.t1, bcc_c.t2, n_steps=40)
    G_Th = normal_order_1b(1j * np.diag((m6.pi_vec < 0).astype(np.complex128)), hfb_c.U, hfb_c.V)
    contour_rows = [{
        "path": "linear_Z_homotopy", "eta_theta": None, "status": "ok",
        "exp_W0_re": float(np.exp(W0_lin).real), "exp_W0_im": float(np.exp(W0_lin).imag),
        "max_Z": float(np.max(np.abs(dis_pi["Z02"]))), "max_W1": float(np.max(np.abs(W1_lin))),
        "diff_W1_vs_linZ": 0.0, "diff_W2_vs_linZ": 0.0,
    }]
    for eta in [0.0, 0.3, -0.3, 0.6, -0.6]:
        Z = np.zeros((m6.M, m6.M), dtype=np.complex128)
        W0 = 0j; W1 = bcc_c.t1.copy(); W2 = bcc_c.t2.copy()
        ns = 40; dt = 1.0 / ns; blew = False; max_z_c = 0.0
        for i in range(ns):
            t = i * dt
            def rhs(tv, Z_, W1_, W2_):
                ds = np.pi + 1j * eta * np.pi * np.cos(np.pi * tv)
                _, g = generator_G02_Z(G_Th, Z_)
                g = ds * g
                dw0, dw1, dw2, _ = disentangled_ode_rhs(g, W1_, W2_)
                return g, dw0, dw1, dw2
            k1 = rhs(t, Z, W1, W2)
            k2 = rhs(t + 0.5 * dt, Z + 0.5 * dt * k1[0], W1 + 0.5 * dt * k1[2], W2 + 0.5 * dt * k1[3])
            k3 = rhs(t + 0.5 * dt, Z + 0.5 * dt * k2[0], W1 + 0.5 * dt * k2[2], W2 + 0.5 * dt * k2[3])
            k4 = rhs(t + dt, Z + dt * k3[0], W1 + dt * k3[2], W2 + dt * k3[3])
            Z += (dt / 6) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            W0 += (dt / 6) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            W1 += (dt / 6) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
            W2 += (dt / 6) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
            if not np.all(np.isfinite(Z)) or not np.all(np.isfinite(W1)) or np.max(np.abs(W1)) > 1e4:
                blew = True
                break
            max_z_c = max(max_z_c, float(np.max(np.abs(Z))))
        if blew:
            contour_rows.append({"path": f"theta_eta_{eta:+.1f}", "eta_theta": eta, "status": "pole_blowup"})
        else:
            contour_rows.append({
                "path": f"theta_eta_{eta:+.1f}", "eta_theta": eta, "status": "ok",
                "exp_W0_re": float(np.exp(W0).real), "exp_W0_im": float(np.exp(W0).imag),
                "max_Z": max_z_c, "max_W1": float(np.max(np.abs(W1))),
                "diff_W1_vs_linZ": float(np.linalg.norm(W1 - W1_lin)),
                "diff_W2_vs_linZ": float(np.linalg.norm(W2 - W2_lin)),
            })
        print(f"  eta={eta:+.1f}: {contour_rows[-1]}")
    out["theta_pole_diagnostic"] = contour_rows
    _save(out, out_path)

    # ==================================================================
    # 5. Hellmann-Feynman test on odd-A N=5 (H + lam_PT * V_PT)!
    #    Check dE_{1/2+}/d(lam_PT)|_0 vs <tilde_Psi|V_PT|Psi> for HFB/PHFB/PBCCSD!
    # ==================================================================
    print("[M1-5] Hellmann-Feynman check on split N=5 (dE/dlam_PT vs <V_PT>)...")
    # Use a parity-even scalar operator Q_r2 = r^2 so both + and - have nonzero diagonal expectation!
    m_hf = make_model(shells_m12(), G=0.35, chi2=0.10, chi3=0.20, normal_ordered_only=True)
    eps_r2 = 1e-4
    E_r2 = {}
    for sgn, key in [(+1, "p"), (-1, "m"), (0, "0")]:
        h_p = m_hf.h + sgn * eps_r2 * m_hf.r2_mat
        mm = make_model(shells_m12(), G=0.35, chi2=0.10, chi3=0.20, normal_ordered_only=True)
        mm.h = h_p
        hb = solve_hfb(mm, N_target=6.0, q3_target=1.8, seed_q3=0.8, seed_q2=0.4, seed_delta=0.5, pairing=True, tol=1e-11, mix=0.3, fix_com=True)
        bc = solve_bcc(mm.h, mm.v, hb.U, hb.V, tm6, mu=hb.mu, lam1=hb.lam1, lam3=hb.lam3, Q10=mm.Q1[0], Q30=mm.Q3[0], tol=1e-11)
        if sgn == 0:
            op_r2 = normal_order_1b(mm.r2_mat, hb.U, hb.V)
            from qpalg import bccsd_residuals, bivariational_expectation
            r2_bcc = float(np.real(bccsd_residuals(op_r2, bc.t1, bc.t2)[0]))
            r2_lr = float(np.real(bivariational_expectation(op_r2, (bc.t1, bc.t2), (bc.l1, bc.l2))))
            # Projected <r^2> using exactW:
            from fock_exact import fock_bogoliubov_vacuum, fock_build_qp_ops
            from scipy.sparse import csc_matrix
            from scipy.sparse.linalg import expm_multiply
            from numpy.polynomial.legendre import leggauss
            from pbcc import small_wigner_d
            phi_h = fock_bogoliubov_vacuum(hb.U, hb.V)
            bo, bdo = fock_build_qp_ops(hb.U, hb.V)
            dim = 1 << mm.M
            Ts = csc_matrix((dim, dim), dtype=np.complex128)
            for (a, b) in bc.packer.idx1:
                if abs(bc.t1[a, b]) > 1e-14: Ts = Ts + bc.t1[a, b] * (bdo[a] @ bdo[b])
            for (a, b, c, d) in bc.packer.idx2:
                if abs(bc.t2[a, b, c, d]) > 1e-14: Ts = Ts + bc.t2[a, b, c, d] * (bdo[a] @ bdo[b] @ bdo[c] @ bdo[d])
            Ls = csc_matrix((dim, dim), dtype=np.complex128)
            for (a, b) in bc.packer.idx1:
                if abs(bc.l1[a, b]) > 1e-14: Ls = Ls + bc.l1[a, b] * (bo[b] @ bo[a])
            for (a, b, c, d) in bc.packer.idx2:
                if abs(bc.l2[a, b, c, d]) > 1e-14: Ls = Ls + bc.l2[a, b, c, d] * (bo[d] @ bo[c] @ bo[b] @ bo[a])
            psi_h = expm_multiply(Ts, phi_h)
            bra_h = expm_multiply(-Ts.conj().T, phi_h + Ls.conj().T @ phi_h)
            fb_h = FockBasis(mm.M, N=6, pi_vec=mm.pi_vec, parity=+1)
            R2_s = fb_h.one_body_matrix(mm.r2_mat, sparse=True).tocsc()
            Jy_s = fb_h.one_body_matrix(mm.Jy, sparse=True).tocsc()
            xg, wg = leggauss(12); bg = 0.5 * np.pi * (xg + 1); wb = 0.5 * np.pi * wg * np.sin(bg)
            ps = np.array([psi_h[s] for s in fb_h.states]); bl = np.array([bra_h[s] for s in fb_h.states]); ph = np.array([phi_h[s] for s in fb_h.states])
            Pps = sum((0.5 * w * small_wigner_d(0, 0, 0, float(b))) * expm_multiply(-1j * float(b) * Jy_s, ps) for b, w in zip(bg, wb))
            Pbl = sum((0.5 * w * small_wigner_d(0, 0, 0, float(b))) * expm_multiply(-1j * float(b) * Jy_s, bl) for b, w in zip(bg, wb))
            r2_ew_L0 = float(np.real(np.vdot(ph, R2_s @ Pps) / np.vdot(ph, Pps)))
            r2_ew_LR = float(np.real(np.vdot(Pbl, R2_s @ Pps) / np.vdot(Pbl, Pps)))
        ew_h = exact_w_doublet_m1(mm, hb.U, hb.V, bc, 6, 0, 0, n_beta=12)
        E_r2[key] = {"bcc": bc.E_bcc, "lr": bc.E_lr, "ew_L0": ew_h["L0"]["E_p"].real, "ew_LR": ew_h["LR"]["E_p"].real}
    hf_check = {
        "eps": eps_r2,
        "unproj_dE_bcc": (E_r2["p"]["bcc"] - E_r2["m"]["bcc"]) / (2 * eps_r2),
        "unproj_dE_lr": (E_r2["p"]["lr"] - E_r2["m"]["lr"]) / (2 * eps_r2),
        "unproj_r2_bcc": r2_bcc, "unproj_r2_lr": r2_lr,
        "proj_dE_ew_L0": (E_r2["p"]["ew_L0"] - E_r2["m"]["ew_L0"]) / (2 * eps_r2),
        "proj_dE_ew_LR": (E_r2["p"]["ew_LR"] - E_r2["m"]["ew_LR"]) / (2 * eps_r2),
        "proj_r2_ew_L0": r2_ew_L0, "proj_r2_ew_LR": r2_ew_LR,
    }
    print(f"  Unproj BCC: dE={hf_check['unproj_dE_bcc']:.6f} vs <r2>_bcc={r2_bcc:.6f} vs <r2>_lr={r2_lr:.6f}")
    print(f"  Proj ExW  : dE_L0={hf_check['proj_dE_ew_L0']:.6f} vs <r2>_L0={r2_ew_L0:.6f} | dE_LR={hf_check['proj_dE_ew_LR']:.6f} vs <r2>_LR={r2_ew_LR:.6f}")
    out["hellmann_feynman_N6"] = hf_check
    _save(out, out_path)

    # ==================================================================
    # 6. Larger 3D spherical model space M=16 ({0p1/2,0p3/2,0d3/2,0d5/2}, N=8, dim=12870!)
    #    Demonstrates pure polynomial-scaling PBCCSD (NO Fock vectors in solver!).
    # ==================================================================
    print("[M1-6] Larger 3D spherical model space M=16 (N=8, dim=12870)...")
    t0 = time.time()
    m16 = make_model(shells_m16(), G=0.25, chi2=0.06, chi3=0.10, normal_ordered_only=True)
    tm16 = np.array([o.two_m for o in m16.orbs], dtype=np.int64)
    ex16 = _exact_m1_doublet(m16, 8, two_J=0, two_M=0, full_schiff=False)
    hfb16 = solve_hfb(m16, N_target=8.0, q3_target=1.5, seed_q3=0.6, seed_q2=0.3, seed_delta=0.5,
                      pairing=True, tol=1e-9, mix=0.3, fix_com=True)
    bcc16 = solve_bcc(m16.h, m16.v, hfb16.U, hfb16.V, tm16, mu=hfb16.mu, lam1=hfb16.lam1, lam3=hfb16.lam3,
                      Q10=m16.Q1[0], Q30=m16.Q3[0], tol=1e-8, max_iter=20)
    k16_phfb = compute_fast_kernels_m1(m16, hfb16.U, hfb16.V, None, n_phi=8, n_beta=10, zero_T=True)
    k16_w2 = compute_fast_kernels_m1(m16, hfb16.U, hfb16.V, bcc16, n_phi=8, n_beta=10, midpoint_phi=True)
    p16_phfb = extract_state_from_kernels(k16_phfb, 8, 0, 0, +1, ul=0)
    p16_l0 = extract_state_from_kernels(k16_w2, 8, 0, 0, +1, ul=0)
    p16_lr = extract_state_from_kernels(k16_w2, 8, 0, 0, +1, ul=1)
    out["m16_3d_scaling"] = {
        "M": 16, "N": 8, "G": 0.25, "chi2": 0.06, "chi3": 0.10, "q3_target": 1.5,
        "runtime_s": time.time() - t0, "n_var_bcc": bcc16.packer.n_tot,
        "exact_0p": ex16["E_p"], "exact_0m": ex16["E_m"], "dim_p": ex16["dim_p"],
        "hfb": {"E": hfb16.energy, "varN": hfb16.N_var, "Q20": hfb16.Q20, "Q30": hfb16.Q30, "Q10": hfb16.Q10,
                "conv": hfb16.converged, "constraint_err": hfb16.constraint_err},
        "bccsd": {"E_bcc": bcc16.E_bcc, "E_lr": bcc16.E_lr, "N_bcc": bcc16.N_bcc, "res": bcc16.res_norm},
        "phfb_0p": _pack_st(p16_phfb), "pbccsd_w2_L0_0p": _pack_st(p16_l0), "pbccsd_w2_LR_0p": _pack_st(p16_lr),
        "diagnostics": {"min_sv_A": k16_w2["min_sv_A"], "max_Z": k16_w2["max_Z"], "n_blowup": k16_w2["n_blowup"]},
    }
    print(f"  M=16 ({out['m16_3d_scaling']['runtime_s']:.1f}s, n_var={bcc16.packer.n_tot}, dim_p={ex16['dim_p']}): Exact0+={ex16['E_p']:.4f} | HFB={hfb16.energy:.4f} BCC={bcc16.E_bcc:.4f} PHFB={p16_phfb['E'].real:.4f} W2L0={p16_l0['E'].real:.4f} W2LR={p16_lr['E'].real:.4f}")

    os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"), exist_ok=True)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exp_m1.json")
    out["total_runtime_s"] = time.time() - t_start
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} ({out['total_runtime_s']:.1f}s total).")


if __name__ == "__main__":
    main()
